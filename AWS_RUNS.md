# AWS Batch runs

**Nextflow runs on your machine; all analysis, triage, and figure tasks run on
Batch.** Keep the orchestrator awake and connected. The repository does not yet
provide an EC2 orchestrator setup.

## 1. Build the worker image

Requires AWS credentials, an AWS CLI supporting `s3api put-object --if-none-match`
(update older installations), Nextflow/Java, running Docker with buildx, and the local
CATH reference and structure accession rosters. The existing Batch infrastructure
in `us-west-1` can be reused; no deployment is needed for each run.

From the intended checkout, build and push whenever code, configuration,
dependencies, or references change:

```bash
repo_root="$HOME/Software/arcadia/2026-aspergillus-bioutility"
cd "$repo_root"
aws sts get-caller-identity
TAG="main-$(git rev-parse --short HEAD)" "$repo_root/build_push_aws_image.sh"
```

Copy the **image URI with its digest** printed at the end.

## 2. Prepare and launch

Use a **new run ID** and unused S3 prefix for a fresh analysis. The tracked
`ogs.txt` contains the human-associated 473 OGs. These commands save a workflow
snapshot and keep logs and resume state outside the checkout. Run them in the
same shell as above, replacing the example run ID and image digest. Paste the
whole block: preparation and launch stop together if any preparation step fails.

The workflow refuses an existing run ID unless you use `-resume`. It records
the first launch in S3; uploading input files under `provenance/` beforehand is allowed.

```bash
run_id=2026_09_human473_example
run_dir="$HOME/Software/arcadia/bioutility-runs/$run_id"
run_bucket=alphafold-v6-aspergillus-structures
run_prefix="aspergillus_bioutility_pipeline/$run_id"
run_uri="s3://$run_bucket/$run_prefix"
batch_image='943220452459.dkr.ecr.us-west-1.amazonaws.com/asp-bioutility@sha256:REPLACE_WITH_DIGEST'

(
set -euo pipefail
if [[ -e "$run_dir" || -L "$run_dir" ]]; then
  echo "Run directory already exists: $run_dir. Resume it or choose a new run ID." >&2
  exit 1
fi
object_count=$(aws s3api list-objects-v2 --bucket "$run_bucket" \
  --prefix "$run_prefix/" --max-keys 1 --no-paginate --query KeyCount --output text)
if [[ "$object_count" != 0 ]]; then
  echo "Run prefix is not empty: $run_uri/. Resume it or choose a new run ID." >&2
  exit 1
fi
mkdir -p "$(dirname "$run_dir")"
mkdir "$run_dir"        # Fail if it already exists.
cp -R "$repo_root/pipeline/nextflow" "$run_dir/workflow"
cp "$repo_root/ogs.txt" "$repo_root/pipeline/pipeline.yaml" "$run_dir/"
git -C "$repo_root" rev-parse HEAD > "$run_dir/git-commit.txt"
nextflow -version > "$run_dir/nextflow-version.txt"
aws s3api put-object --bucket "$run_bucket" --key "$run_prefix/provenance/ogs.txt" \
  --body "$run_dir/ogs.txt" --if-none-match '*' > /dev/null
cd "$run_dir"

nohup caffeinate -i nextflow -log "$run_dir/.nextflow.log" \
  run "$run_dir/workflow/main.nf" -profile aws -ansi-log false \
  --run_id "$run_id" --mode full \
  --orthogroups "$run_uri/provenance/ogs.txt" --batch_image "$batch_image" \
  --outdir "$run_dir/published" \
  -work-dir "s3://alphafold-v6-aspergillus-structures/nextflow-work/$run_id" \
  > "$run_dir/run.log" 2>&1 < /dev/null &
)
```

On Linux, omit `caffeinate -i`. On macOS it prevents idle sleep, but **keep the
lid open**. Workers use the configuration baked into the image; editing the
saved YAML does not change a running analysis. Save the launch command and its
variable values so you can repeat it exactly.

## 3. Monitor and confirm completion

```bash
tail -f "$run_dir/run.log"
# Detailed errors, Batch job IDs, and final workflow statistics:
tail -f "$run_dir/.nextflow.log"
```

`Submitted` means queued, not complete. For a specific job:
`aws batch describe-jobs --jobs JOB_ID --region us-west-1`.

Completion means `Workflow completed` with no failed or unfinished tasks,
including `TRIAGE` and `FIGURES_AGGREGATE`. Results are in S3 under
`$run_uri/summaries/`, `$run_uri/triage/`, and `$run_uri/figures/`.
Logs, the resume cache, and Nextflow reports remain local. Batch skips optional
UniProt name enrichment; scoring is unaffected.

## If the run stops

The AWS profile allows **five total Batch attempts for host termination**,
separately from three Nextflow retries for selected container exit codes.
Other failures still stop the run; inspect the error before resuming.

Once the old orchestrator has stopped, archive its logs and reports, then repeat
**only the Nextflow launch command from the same directory**, adding
`-resume SESSION_UUID` before the output redirection. Find `Session UUID` in the
old detailed log; redirect the new output to `"$run_dir/resume.log"`.
Do not repeat fresh-run preparation when resuming.
Keep the image, inputs, workflow, scientific configuration, Nextflow version,
and S3 work directory unchanged.

**Preserve `"$run_dir/.nextflow"`—S3 outputs alone are insufficient for resume.**
Check for `Cached process` entries, then successful completion of new jobs.
The September human-473 run recovered this way and completed all 430 eligible
OGs; the remaining 43 were excluded by the domain eligibility gate.
