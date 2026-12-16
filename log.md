# PC-90023 research notes — 16 December 2026 UTC

07:36–07:38. Proposal #561, public Founding entry, GitHub all-state
search and contributions index. No solution found. The quantitative
part (a) asks for >=0.4145 at unit width, rather than just any increment.
Inspected lowrank/3d-blaschke-lebesgue at b928038, README, manuscript
and continuation; fetched Jiang 2610.13964, Bogosel 2608.26395 and
Nishioka 2606.01754. The sharper 0.4144 proof has two different
bottlenecks: cap method about .414411 and clipped hull about .414447.
A tighter quadrature of only one branch is insufficient.

07:38–07:40. Explored stronger completion weights and centroid
corrections but the radial branch needs improving in any case.
Read Jiang §6.2 (closed-form single-contact positive profile) and the
radial, hull, and opposite-edge arguments of lowrank. Considered
adding slack to the flux inequality, or computing the exact support
of the three-ball lens. Simpler: split the tangential component
between the second contact and the circumsphere. The choice of a
share at most 1/2 guarantees that the coefficient of the radial
slack is safe. Three disjoint azimuthal sectors per contact.
Launched a recheck of the pinned lowrank verification files at
52/192 bits, python3 -B base/verify.py --cpp-bits 52 --interval-bits 192
--output ../recheck.

07:40–07:42. rad.py floating exploratory integration: a tangent
at .482 works better for the new comparison than .493. sector.py
suggests ~.414668 at the final radial endpoint .608666 with 2048
rings and 24 bins per half-sector. The old near-Jung bucket
formulas look sufficient from row 23 (zero-indexed) onwards.
Target .41465. Need rigorous one-sided comparisons on the whole
domain and an independent check.

07:42–07:44. Arb at 128 bits, and a separate rational level-sum
method (no trigonometric library). Disabling the second contact
failed the target. Searched recent papers on OpenAlex and GitHub
as well as title and number searches on Physics Commons. Found
Mingchang Liu's 12 December Zenodo paper (specific record 25122121),
one day after the proposal's cutoff. Checked the record, latest version,
MD5 eadbb026e2964eb26a2485591fe35339 of the 61-page PDF, Theorem 1.1,
the introduction and parts of the outline/proof including the end
of Theorem 1.2. This is a claim to the FULL result; we did not verify
that argument. Do not call our weaker bound the literature record.
Submit only for the explicit quantitative question (a) and give
a separate circumradius consequence beyond the universal value.

07:44–07:46. Added the 0.42 estimate through R=241/400. In particular
do not assume an obtuse contact separation below .600. Use no
positive caps on [.597,.600]. At the other end keep rows 23 to
511 of the lowrank bound. The full upstream 52/192-bit numerical
verification passed after 292 s here, 584 active leaves, 3200 hull
derivative boxes; its smallest dyadic lower endpoint on those
489 rows is recorded separately. Our direct Arb version agrees.
Rechecked the normalization and signs of both integral sums.
Final bound.py passed, radial minimum above .4146678 and the
restricted hull above .4146573. With all shares set to zero
the .42 test now fails at [.6015,.6022], as intended. The independent
layers.py gives radial bounds above .4201009 (first group) and
.4146621 (second). See check_output.txt.

07:46–07:49. Wrote the proof and read back the typeset equations.
Inspected the p=0 and p=1/2 endpoints, directions on sector boundaries,
zero radial slack and points strictly inside the circumsphere, the
diameter-to-containment argument, the four-contact reduction and
overlap of the two radius ranges. Verified the clipped-hull formulas
and the exact reference label in the pinned source and the source's
zero-based grid. No claim of Lean verification of (1), no review or
endorsement of Liu's result.
