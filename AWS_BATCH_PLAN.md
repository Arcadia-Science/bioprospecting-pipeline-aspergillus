# Plan: AWS Batch support for the Aspergillus bioutility pipeline

## Context

`2026-aspergillus-bioutility` currently runs its Nextflow pipeline **local-only**
(`-profile local` / `-profile conda`). Nextflow acts purely as a DAG scheduler:
per-OG steps read inputs from S3 and stream heavy artifacts back to S3 via
`paths.py`/`io.py`, and the only Nextflow-tracked outputs are tiny "fragment"
sentinel CSVs. We want to run the expensive per-OG fan-out on **AWS Batch** so it
scales beyond one machine, while keeping the orchestrator runnable from a laptop
(+ `screen`/`tmux`).

The METL project (`2025-metl`) already runs Nextflow on `awsbatch`, but its model
does not port directly here. The blockers, established in analysis:

1. **Reference data** (CATH50 foldseek DB + `*_present_genes.txt`) is read from the
   local repo tree, not S3 — foldseek memory-maps the DB from local disk and can't
   read `s3://`. **RESOLVED already:** the DB was trimmed 2.8 GB → 341 MB (dropped
   the unused `cath50_seq*`, `*_taxonomy`, `_mapping`, `_clu*` families; kept the
   structural search DB + `cath-domain-list.txt`) and validated with a full one-OG
   `domain_only` run (`run_id=2026_07_trimtest01`, exit 0, 4 CATH clusters / 234
   domain rows on a 160-member OG). Plan: **bake** the trimmed reference into the
   image (ECR layer cached once per spot instance).
2. **`params.repo_root = ${projectDir}/../..`** is a host path injected into
   container commands, and `run_step.py` does `os.chdir(repo_root)` so `Config`'s
   *relative* reference paths resolve against CWD. In a Batch container that path
   doesn't exist. Fix: resolve reference paths against an explicit `base_dir`
   instead of chdir.
3. **The reduces are local-first.** `TRIAGE`/`FIGURES` chdir to the repo and write
   the real `data/` tree; triage's outputs are `_local()` and untracked (lost in a
   container); figures drives a Jupyter notebook + reads a hardcoded relative repo
   path. Fix: **do not containerize them** — run them on the `local` executor.
4. **Heavier image** than METL's single-tool rosetta image (foldseek, MAFFT,
   IQ-TREE + Python env incl. `tmtools` for TM-align). Mechanical; bioconda.
5. **`listdir_cached`** process-global cache — a NON-issue under Nextflow (every
   task is a separate process/container; cache never spans tasks). No action.

**Intended outcome:** a **hybrid-executor** pipeline — per-OG `RUN_STEP` on
`awsbatch` in a baked bioconda image; `RESOLVE_OGS`/`AGGREGATE*`/`TRIAGE`/`FIGURES`
on `local`. Only fragments + summary CSVs cross the S3↔head boundary. The per-OG
CWD-decoupling (Phase 1) is independently valuable and fully validatable locally.

---

## Phase 1 — Decouple the per-OG path from CWD  *(code; local-validatable)*

Make `RUN_STEP` produce identical output regardless of process CWD by resolving
`Config`'s relative reference paths against an explicit `base_dir` instead of
`os.chdir`.

### 1a. `pipeline/aspergillus_bioutility/config.py` — add `base_dir`
- `load_config(path=None, *, run_id_override=None, base_dir=None)`.
- Resolution precedence: explicit `base_dir` arg > `ASP_BASE_DIR` env var > *none*
  (leave relative paths relative → preserves current local behavior exactly).
- Apply a `_rel(raw)` helper (absolute stays absolute; relative → `base_dir / raw`
  when a base is set) to: `cath_db_local`, `cath_domain_list_local`,
  `afdb_present_genes_dir`, `local_results_dir`, `local_cache_dir`.
- Apply `_rel` in BOTH places `local_results_dir` is derived: the early computation
  (config.py:142, used by `_sticky_run_id_from_lock`) AND the Config constructor,
  so the sticky-lock path and the Config agree.
- `fingerprint()` already excludes all local paths — run identity unaffected.
- Test-safe: `test_config.py`/`test_paths.py` never reference the DB paths, pass an
  absolute `tmp_path` for `results_dir`, and adding a `base_dir` kwarg breaks no call.

### 1b. `pipeline/aspergillus_bioutility/steps/run_step.py`
- Delete `os.chdir(args.project_root)` (line 126); pass `base_dir=args.project_root`
  into `load_config`. Rename `--project-root` → `--base-dir`. Drop `import os`
  (used only for the chdir).

### 1c. `pipeline/nextflow/modules/analysis.nf`
- Update the `RUN_STEP` command flag `--project-root` → `--base-dir`.

### Out of scope for Phase 1 (intentional)
Reduces run `local` on the head node against the real repo, unchanged.
`AGGREGATE`/`AGGREGATE_DISCORDANCE` never pass `--project-root` (already
infra-agnostic); `TRIAGE`/`FIGURES`/`RESOLVE_OGS` are genuinely repo-coupled.

### Tests
- Existing config/paths tests pass unchanged.
- Add a test: relative `results_dir`/DB path + `base_dir=<abs>` → absolute,
  CWD-independent paths; `base_dir` unset → today's relative-to-cwd resolution.

### Phase 1 verification (NO AWS)
- `cd pipeline && pytest tests/test_config.py tests/test_paths.py`
- Re-run the one-OG local pipeline and diff `data/summaries/*.csv` against the
  `2026_07_trimtest01` baseline — must be identical:
  ```
  conda activate aspergillus-bioutility-env
  nextflow run pipeline/nextflow/main.nf -profile local \
    --run_id 2026_07_trimtest02 --orthogroups ogs_trimtest.txt --mode domain_only
  ```

---

## Phase 2 — Dockerfile for the per-OG image  *(build-validatable)*

Base on micromamba; install `envs/dev.yml`; bake the trimmed reference.
- Tools (from `envs/dev.yml`): `mafft=7.526`, `iqtree=3.1.2`, `hmmer=3.4`,
  `foldseek=9.427df8a`. **TM-align is the Python `tmtools==0.3.0` — no separate
  binary; no `famsa` binary.** Python: numpy, pandas, scipy, scikit-learn,
  matplotlib, biopython, ete3, boto3, s3fs, fsspec, pyyaml, joblib, arcadia-pycolor.
- `pip install -e /opt/asp/pipeline`.
- Bake at `ASP_BASE_DIR=/opt/asp`: trimmed `data/reference/` (~341 MB),
  `*_present_genes.txt` (~3 MB), `pipeline/pipeline.yaml`. (No jupyter/notebook —
  figures is a local reduce.)
- `ENV ASP_BASE_DIR=/opt/asp`; `--platform linux/amd64`; nonroot user.
- Push to ECR; reference by **digest, not `:latest`**.
- Build check: `docker run … foldseek easy-search <sample.pdb>
  /opt/asp/data/reference/cath50 …` succeeds.

---

## Phase 3 — Nextflow `aws` profile (per-process executors)

Do NOT globally override `repo_root`/`config` (local reduces need head-node paths).
Add dedicated `run_step_*` params defaulting to the head-node values:

```groovy
params {
    run_step_base_dir = params.repo_root
    run_step_config   = params.config
}
profiles {
  aws {
    workDir = 's3://alphafold-v6-aspergillus-structures/nextflow-work'
    params.run_step_base_dir = '/opt/asp'
    params.run_step_config   = '/opt/asp/pipeline/pipeline.yaml'
    process {
      withName: 'RESOLVE_OGS|AGGREGATE|AGGREGATE_DISCORDANCE|TRIAGE|FIGURES' {
        executor = 'local'
      }
      withName: 'RUN_STEP' {
        executor      = 'awsbatch'
        container     = '<ecr>@sha256:<digest>'
        queue         = { task.cpus >= 4 ? 'asp-4xlarge-queue' : 'asp-xlarge-queue' }
        errorStrategy = { task.exitStatus in [143,137,104,134,139] ? 'retry' : 'terminate' }
        maxRetries    = 3
      }
    }
    aws {
      region = 'us-west-1'
      batch  { maxParallelTransfers = 8; maxTransferAttempts = 3; delayBetweenAttempts = '5 sec' }
      client { uploadStorageClass = 'INTELLIGENT_TIERING' }
    }
  }
}
```
`RUN_STEP`'s command uses `${params.run_step_base_dir}` (`--base-dir`) and
`${params.run_step_config}` (`--config`).

---

## Phase 4 — AWS Batch infrastructure

Mirror `2025-metl/AWS_SETUP.md`, asp-specific:
- Two spot compute environments + queues keyed to `step_cpus`: `asp-xlarge-queue`
  (1–2 cpu) and `asp-4xlarge-queue` (`domain_rf`, `structural_peripherality`,
  `tm_scores` = 4 cpu).
- Job role: read `s3://arcadia-noveltree/*`; read/write
  `s3://alphafold-v6-aspergillus-structures/*`.
- Job-state timeouts (~10 min) on RUNNABLE reasons.
- Prefer IaC (CDK/Terraform) over click-ops if feasible.

---

## Phase 5 — Validation ladder (parity-driven)

1. `-stub-run` on `-profile aws` → validates DAG wiring + executor assignment.
2. One-OG hybrid run (`OG0000742`): per-OG on Batch, reduces local; diff summaries
   vs the Phase-1 local baseline → parity.
3. 11-OG functional set (`ogs_functionaltest.txt`; includes anti-race `OG0000220`).
4. `--orthogroups all` full run.

## Risks
1. Mixed `awsbatch`+`local` executors sharing an S3 `workDir` — the one unverified
   behavior; smoke-tested at ladder step 2. Fallback: local scratch workDir.
2. bioconda availability of `foldseek=9.427df8a`/`mafft`/`iqtree` on linux/amd64.
3. Spot-interruption exit codes — confirm the `retry` code list.

## Non-changes
- Reduces stay local (the right thing).
- `listdir_cached` untouched.

## Sequencing
Phase 1 is independent and validatable today. Phases 2–5 gate on it.
