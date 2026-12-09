# Running the pipeline on AWS

**Build the image on your laptop, run Nextflow on your own EC2 instance, and let
AWS Batch run the analysis.** Once Nextflow is running on EC2, you can disconnect.

Assumes you have the repository checked out, the conda environment activated,
and AWS credentials configured. You also need **access to an existing AWS Batch
queue**, AWS CLI v2, and Docker with buildx running locally. The queue's workers
must support x86-64 images and jobs requesting up to 8 CPUs and 48 GB of memory.

If you need to provision a queue, the Batch template requires an EC2 instance
profile ARN, a comma-separated list of subnet IDs, and a security group ID from
your deployment environment. Supply them as `InstanceProfileArn`, `Subnets`, and
`SecurityGroupId` when creating the stack. The default `InstanceTypes` includes
64 GiB workers for triage and the figure reductions. If you override it,
keep a type available in the selected subnets with at least 8 vCPUs and
48 GB of allocatable memory after system reservations.
[Batch template](infra/cloudformation/asp-batch.yaml)

## 1. Prepare inputs and build — laptop

Set the checkout path and your existing queue name. Use the queue's AWS region:

```bash
repo_root="$HOME/Software/arcadia/bioprospecting-pipeline-aspergillus"
export AWS_DEFAULT_REGION=us-west-1
batch_queue=YOUR_BATCH_QUEUE
cd "$repo_root"
```

If CATH or the structure accession lists are missing, run acquisition first:

```bash
make nextflow-acquire NF_PROFILE=local \
  SAMPLESHEET="$repo_root/data/noveltree_inputs/noveltree_samplesheet_aspergillus_2026_04_20.csv"
```

This downloads reference data and structures, uploads structures to the configured
S3 bucket, and creates the local accession lists. Wait for acquisition to finish.
The analysis uses upstream NovelTree inputs configured in
`"$repo_root/pipeline/pipeline.yaml"`; acquisition does not generate those inputs.

Build from the code and scientific configuration you intend to run:

```bash
REGION="$AWS_DEFAULT_REGION" TAG="main-$(git rev-parse --short HEAD)" \
  bash "$repo_root/build_push_aws_image.sh"
```

The build script uses **your AWS account**. Copy the printed image URI ending
in `@sha256:…`. Rebuild when code, dependencies, configuration, or references change.

## 2. Prepare a run folder — laptop

Choose a **new run ID** and an OG list. Use the
[cohort-selection commands](docs/aws-cohorts.md) to generate an eligible cohort
and record families above the configured limit. Nextflow checks the selected
orthogroups against the same `run.gating.max_og_members` setting. The shipped
value of 700 matches the publication run.
Test a new image with a small smoke cohort, then launch the full cohort under a
different run ID.

```bash
run_id=2026_12_all_example
cohort="$HOME/bioutility-all-ogs.txt"
batch_image='PASTE_IMAGE_URI_WITH_DIGEST'
run_dir="$HOME/bioutility-runs/$run_id"
run_uri="s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/$run_id"

(
set -euo pipefail
mkdir -p "$(dirname "$run_dir")"
mkdir "$run_dir"  # Refuses an existing local run directory.
cp -R "$repo_root/pipeline/nextflow" "$run_dir/workflow"
cp "$cohort" "$run_dir/ogs.txt"
cp "$repo_root/pipeline/pipeline.yaml" "$run_dir/pipeline.yaml"
printf '%s\n' "$batch_image" > "$run_dir/image-uri.txt"
printf '%s\n' "$AWS_DEFAULT_REGION" > "$run_dir/region.txt"
git -C "$repo_root" rev-parse HEAD > "$run_dir/git-commit.txt"
aws s3api put-object --bucket alphafold-v6-aspergillus-structures \
  --key "aspergillus_bioutility_pipeline/$run_id/provenance/ogs.txt" \
  --body "$run_dir/ogs.txt" --if-none-match '*' > /dev/null
)
```

If preparation fails, resolve it before continuing. The workflow also refuses
an existing run ID without `-resume`. The saved YAML is a record; workers use
its copy baked into the image.

Add your queue, region, and worker resource settings to the run folder:

```bash
cat > "$run_dir/aws.config" <<EOF_CONFIG
executor.queueSize = 512
profiles {
  aws {
    aws.region = '$AWS_DEFAULT_REGION'
    process {
        queue = '$batch_queue'
        withName: 'TM_SCORES|STRUCTURAL_PERIPHERALITY' { memory = '8 GB' }
        withName: 'AGGREGATE|AGGREGATE_DISCORDANCE' { cpus = 4; memory = '16 GB' }
        withName: 'TRIAGE|FIGURES_AGGREGATE' { cpus = 8; memory = '48 GB' }
        withName: 'FIGURE_OG' { cpus = 4; memory = '24 GB' }
    }
  }
}
EOF_CONFIG
```

`queueSize` limits submitted tasks. Your Batch compute environment controls the
actual CPU capacity; this setting does not change that limit.

## 3. Create your EC2 head node — AWS console

In the same region, choose **EC2 → Launch instance**:

- Name it something recognizable, such as `YOUR_NAME-bioutility-head`.
- Select **Amazon Linux 2023, x86-64**, **t3.xlarge**, and **On-Demand**.
- Choose your SSH key pair and 100 GB of disk space.
- Use a subnet with internet access and a public IP; allow SSH from your IP.
- Under advanced details, attach your EC2 IAM instance profile for Batch and S3 access.

Launch it and save its **instance ID** and **public IP**. This machine runs
Nextflow only; the Batch workers run the scientific software.

Back on your laptop, transfer the prepared folder and connect:

```bash
head_id=YOUR_INSTANCE_ID
head_ip=YOUR_PUBLIC_IP
ssh_key="$HOME/.ssh/YOUR_KEY.pem"
ssh -i "$ssh_key" "ec2-user@$head_ip" 'mkdir -p /home/ec2-user/bioutility-runs'
scp -i "$ssh_key" -r "$run_dir" "ec2-user@$head_ip:/home/ec2-user/bioutility-runs/"
ssh -i "$ssh_key" "ec2-user@$head_ip"
```

## 4. Install Nextflow and launch — EC2

Install [Java 21](https://docs.aws.amazon.com/corretto/latest/corretto-21-ug/amazon-linux-install.html)
and [Nextflow](https://docs.seqera.io/nextflow/install) on this new instance:

```bash
sudo dnf install -y java-21-amazon-corretto-headless
mkdir -p "$HOME/bin"
cd "$HOME/bin"
curl -fsSL https://get.nextflow.io | NXF_VER=24.10.4 bash
export PATH="$HOME/bin:$PATH"
export NXF_VER=24.10.4
export NXF_OPTS='-Xms512m -Xmx10g'
nextflow -version
aws sts get-caller-identity
```

[Amazon Linux 2023 includes AWS CLI](https://docs.aws.amazon.com/linux/al2023/ug/awscli2.html). No Docker or pipeline conda environment is
needed on the head node. Now use the same run ID you prepared locally:

```bash
run_id=2026_12_all_example
run_dir="/home/ec2-user/bioutility-runs/$run_id"
cd "$run_dir"
export AWS_DEFAULT_REGION=$(cat "$run_dir/region.txt")
run_uri="s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/$run_id"
batch_image=$(cat "$run_dir/image-uri.txt")

nohup nextflow -log "$run_dir/.nextflow.log" -c "$run_dir/aws.config" \
  run "$run_dir/workflow/main.nf" -profile aws -ansi-log false \
  --run_id "$run_id" --mode full --orthogroups "$run_uri/provenance/ogs.txt" \
  --batch_image "$batch_image" --outdir "$run_dir/published" \
  -work-dir "s3://alphafold-v6-aspergillus-structures/nextflow-work/$run_id" \
  > "$run_dir/run.log" 2>&1 < /dev/null &
echo $! > "$run_dir/nextflow.pid"
tail -f "$run_dir/run.log"
```

Ctrl-C exits `tail`, not Nextflow. Once jobs are being submitted, you can close
SSH. Keep the EC2 instance running until the workflow finishes.

## 5. Monitor, finish, and stop

Reconnect to EC2 to read `"$run_dir/run.log"` or `"$run_dir/.nextflow.log"`.
Use the AWS Batch console to inspect your queue's jobs, logs, and retries.
`Submitted` means queued, not completed. Large TM-score jobs can take many hours;
Spot host termination is retried automatically, up to five total Batch attempts.

Completion means **Nextflow reports a successful finish**, with no failed or
unfinished tasks, including `TRIAGE` and `FIGURES_AGGREGATE`. Check the report at
`"$run_dir/published/data/nextflow_reports/report.html"`. Results are in S3 under
`"$run_uri/summaries/"`, `"$run_uri/triage/"`, and `"$run_uri/figures/"`.
OGs excluded by the domain eligibility gate are expected, not failures.

After confirming completion, stop **your head node** from your laptop:

```bash
aws ec2 stop-instances --instance-ids "$head_id"
```

Shutdown is manual. Stop rather than terminate if you might need to resume;
the disk contains the Nextflow cache. Batch workers scale down separately.
Stopping the head node during a run does not cancel its Batch jobs.

## If you need to resume

Inspect the failure first and confirm the previous Nextflow process has exited.
On the same EC2 disk, keep the run folder, `.nextflow` cache, workflow, inputs,
image, and S3 work directory. Find **Session UUID** in the detailed log.

Archive the old logs and reports, then repeat **only the Nextflow launch command**
from step 4, adding `-resume SESSION_UUID` before the output redirection. Redirect
to `"$run_dir/resume.log"` and confirm `Cached process` messages appear. Do not
repeat preparation or upload a new OG list. Re-export the PATH, Nextflow version,
and run variables when reconnecting; a stopped/restarted instance may have a new IP.

Preflight checks the resolved cohort, worker references and image, and the run
root recorded for the session. For an older run missing its S3 marker, verify
the original destination and settings before adding `--allow_legacy_resume true`.

To cancel intentionally, send SIGTERM to the Nextflow PID in
`"$run_dir/nextflow.pid"` after confirming it is still that process. Wait for
Nextflow and its Batch jobs to stop before stopping EC2.
