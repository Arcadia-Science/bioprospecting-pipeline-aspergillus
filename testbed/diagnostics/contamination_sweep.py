"""Does 'this family is genuinely more varied' explain the observed z magnitudes?

Sweeps the contamination rate (fraction of members that are genuinely exceptional) and the
effect size, plus a heterogeneous case where every group draws its own rate. Group sizes are
matched to the real structural groups so the comparison is fair.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "testbed" / "data"
sys.path.insert(0, str(REPO / "pipeline"))
from aspergillus_bioutility.lib.peripherality_common import _mad_z  # noqa: E402

T = 3.5
obs = {
    m: pd.read_csv(DATA / f"{m}.csv.gz", low_memory=False)
    for m in ("physchem", "patristic", "structural")
}
sizes = obs["structural"].dropna(subset=["z"]).groupby(["orthogroup", "domain"]).size().tolist()


def run(sizes, cont, shift, seed=0, hetero=False):
    rng = np.random.default_rng(seed)
    mx, pf = [], []
    for n in sizes:
        # heterogeneous: each group gets its own rate, mean ~10%, long right tail
        c = rng.beta(0.7, 6.0) if hetero else cont
        x = rng.standard_normal(n)
        k = rng.binomial(n, c)
        if k:
            x[rng.choice(n, k, replace=False)] += shift
        z = _mad_z(x)
        mx.append(float(np.max(z)))
        pf.append(bool(np.max(z) >= T))
    return float(np.median(mx)), float(np.max(mx)), 100 * float(np.mean(pf))


print("Does MORE genuine variation explain a high max z?  group sizes matched to structural")
print(
    f"{'contamination':>14} {'shift':>7} {'median max z':>13} {'largest':>10} {'% grp flagged':>14}"
)
for cont in (0.0, 0.02, 0.05, 0.10, 0.20, 0.30, 0.45):
    med, mx, pf = run(sizes, cont, 4.0)
    print(f"{cont:>13.0%} {4.0:>7.1f} {med:>13.2f} {mx:>10.1f} {pf:>13.1f}%")

print("\nHolding contamination at 5%, pushing the effect size instead:")
for shift in (2.0, 4.0, 8.0, 16.0, 32.0):
    med, mx, pf = run(sizes, 0.05, shift)
    print(f"{'5%':>13} {shift:>7.1f} {med:>13.2f} {mx:>10.1f} {pf:>13.1f}%")

med, mx, pf = run(sizes, None, 4.0, hetero=True)
print(
    f"\n{'heterogeneous':>13} {4.0:>7.1f} {med:>13.2f} {mx:>10.1f} {pf:>13.1f}%"
    "   each group its own rate (mean ~10%, long tail)"
)

print("\nOBSERVED:")
for m, df in obs.items():
    g = df.dropna(subset=["z"]).groupby(["orthogroup", "domain"]).z.max()
    print(f"{m:>13} {'':>7} {g.median():>13.2f} {g.max():>10,.0f} {100*(g>=T).mean():>13.1f}%")
