# A two-contact estimate for bodies of constant width in three dimensions

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).\
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
programming, verification and writing.

[Paper](proof.pdf) · [Source](proof.md) · [Verification output](check_output.txt) ·
[Log](log.md) · [Redacted research record](trace/actions.jsonl)

[PC-90023](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90023)
([proposal #561](https://github.com/OpenRSI-Foundation/physics-commons/issues/561)),
partial result for (a). For constant width w and minimum enclosing radius R:

- Volume is strictly greater than **0.41465 w³**.
- If **R ≤ 0.6025 w**, volume is strictly greater than **0.42 w³**,
  exceeding the Meissner value at that width.

Mingchang Liu's [12 December 2026 manuscript](https://doi.org/10.5281/zenodo.25122121)
claims a complete solution in Theorem 1.1. We have not verified that proof.
Our results do not use it, nor do we claim a current record. We strengthen
the single-contact method described in [Jiang §6](https://arxiv.org/pdf/2610.13964v1)
by splitting the tangential component between two contacts. The universal
bound additionally uses an intermediate inequality from
[lowrank §11](https://github.com/lowrank/3d-blaschke-lebesgue/blob/b92803823559576ecf6d487524c36a91d2e06740/volume_bound_04144.tex#L1455).

## Reproduction

No official checking program. With Python 3.12 and python-flint 0.9.0
in a virtual environment:

```sh
python3 -m pip install python-flint==0.9.0
python3 -B bound.py
python3 -ISB layers.py
```

The first script uses Arb ball arithmetic for both branches (a few seconds).
The second checks the entire radial branch by a different integration
variable with fractions and integer square roots (standard library only).
Both must print PASS. Negative control: `python3 -B bound.py --control`
must exit 1 at "radial target" when the second contact is disabled.

The paper uses (5) from the pinned prior work. To reproduce our additional
check of its underlying numerical certificates, in an independent checkout of
[lowrank's repo](https://github.com/lowrank/3d-blaschke-lebesgue/tree/b92803823559576ecf6d487524c36a91d2e06740)
at that exact commit, with g++ supporting signed 128-bit integers:

```sh
cd verification
python3 -B verify.py --cpp-bits 52 --interval-bits 192 --output recheck
python3 - <<'PY'
import json
from fractions import Fraction as F
a=json.load(open("recheck/weighted_hull_report.json"))["levels"]
assert [i["index"] for i in a]==list(range(512))
assert all(a[i]["R2hi"]==a[i+1]["R2lo"] for i in range(511))
assert F(a[23]["R2lo"])<F("0.608666")**2
x=min(F(t["bound"][0]) for t in a[23:])
print(x,float(x),x>F(8293,20000))
PY
```

This last run took about five minutes. It checks the earlier author's
numerical premises, not a Lean formalization of our result. See the paper
for how (5) enters only at larger radii. The redacted record contains
timestamped research tool calls and outputs, including intermediate code,
failed controls, and the status search. Long outputs and combined calls
may be excerpted; personal data, unrelated work and administration are omitted.
