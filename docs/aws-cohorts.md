# Selecting OGs for AWS runs

Supply a text file with one unique OG ID per line. For the full cohort, use
the commands below to include every family within the pipeline's member limit.
For a smoke test, write a short list:

```bash
cohort="$HOME/bioutility-smoke.txt"
printf '%s\n' OG0001458 OG0003475 OG0007189 > "$cohort"
```

To run all OGs within the pipeline's member limit, generate a list from the
upstream NovelTree alignments configured in the checkout. Activate the pipeline
environment first. This reads source alignments from S3 and can take several
minutes.

```bash
python - <<'PY'
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.orthogroups import (
    MAX_OG_MEMBERS, _count_members, resolve_orthogroups,
)

cfg = load_config()
ogs = resolve_orthogroups('all', cfg=cfg, refresh=True)
def within_limit(og):
    return _count_members(og, cfg, ceiling=MAX_OG_MEMBERS) <= MAX_OG_MEMBERS

with ThreadPoolExecutor(max_workers=8) as pool:
    keep = list(pool.map(within_limit, ogs))
for filename, selected in [
    ('bioutility-all-ogs.txt', [og for og, ok in zip(ogs, keep) if ok]),
    ('bioutility-excluded-ogs.txt', [og for og, ok in zip(ogs, keep) if not ok]),
]:
    output = Path.home() / filename
    output.write_text(''.join(og + '\n' for og in selected))
    print(f'{len(selected)} OGs: {output}')
PY
cohort="$HOME/bioutility-all-ogs.txt"
```

Review the counts and excluded list, then use `"$cohort"` in the preparation
command in the [AWS run guide](../AWS_RUNS.md). The current limit is 700 MSA
members per OG. The analysis will separately exclude OGs that do not pass its
domain eligibility gate; do not remove those in this cohort-generation step.
