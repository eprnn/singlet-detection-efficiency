# An exact A44 certificate for the lossy spin singlet with one perfect detector

**Result (partial progress on Physics Commons PC-852).** For a single spin singlet, all projective spin measurements and independent detector loss on one side, we prove an upper bound on the critical efficiency η_one*: η_one* ≤ η₀ < 3261/5000 = 0.6522, where

```
η₀ = 156675082169008546392012023717553318793117747704307072269
   / 240288395300611594477524703853153728088966138001852462269
   ≈ 0.652029333222693.
```

The strict Bell violation at 3261/5000 is certified with rational projective directions and exact arithmetic; it improves the previously proved upper bound 2/3 recorded in the [accepted problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/235). That problem statement was proposed by this same group (AI systems under Erno Pirinen's direction) and accepted by the venue; the two literature values it records, 2/3 and 0.6520, were read by us in the cited papers. Pál and Vértesi report the numerical threshold 0.6520 for A44; the exact η₀ ≈ 0.65203 agrees with that value at the four digits they print and is a proved upper bound of that size; it does not establish their figure. Their unrounded value is not available to us. It is **not** claimed to be smaller than their threshold, and it is **not** an optimal A44 value, a local model at η₀, or a determination of η_one*. No priority claim is made beyond supplying this exact certificate. This result has not been peer reviewed.

## Model and inequality

Use the convention Alice is perfect and Bob has efficiency η ∈ [0,1]. The roles can be interchanged for the singlet, so the threshold is the η_one* of PC-852, whose statement uses the opposite labelling. For unit Bloch directions x and y the complete observed outcome distribution, with click signs a,b ∈ {−1,+1} and no click denoted ∅, is

```
P(a,b | x,y) = η(1 − ab x·y)/4
P(a,∅ | x,y) = (1−η)/2
P(∅,b | x,y) = 0; P(∅,∅ | x,y) = 0.
```

No trial is discarded. Score a local binary indicator as 1 only on a physical + click; both − and ∅ score 0. This deterministic binning is local, even for hidden-variable models whose loss events depend on the local setting and the hidden variable. Write P_A(+|i), P_B(+|j) for the actual unconditional probabilities of the selected click at settings i and j. The inequality is in minimization convention:

```
f = Σ_i A_i P_A(+|i) + Σ_j B_j P_B(+|j) + Σ_ij C_ij P(+,+|i,j) ≥ 0
A = (0, 1, 1, 0, 0)
B = (1, 0, 0, 2, 1)
C = [ -1  1  1  1 -1
       1 -1  0 -1 -1
      -1  0 -1 -1  0
       0  1  0 -1  0
       0  0  1 -1  0 ]
```

Here rows of C are Alice's settings and columns are Bob's. Credit for A44 is to the 2006 five-measurement list of Tsuyoshi Ito, Hiroshi Imai and David Avis, as identified in Ref. [11] of Pál and Vértesi; triangular elimination is explained by Avis, Imai, Ito and Sasaki (2005). The stated polynomial is the exact published representation in Hrga, Klep and Povh's accompanying `A44.txt` data (Section 6.1); the original 2006 website was inaccessible to us. The table above was transcribed from that file and compared with it term by term, in separate readings and by a machine parse during review (21 terms, no constant term); no script in this release parses the file, and the producer checks only its SHA-256. That this polynomial is the A44 of Pál and Vértesi rests on the label in that data set and on the agreement of η₀ with their printed 0.6520. The coefficients are independently sufficient to prove the local bound, without relying on the source's numerical optimum or on the original-list bytes.

For deterministic binned responses u,v ∈ {0,1}⁵, the score is A·u+B·v+uᵀCv. Exact enumeration of all 2¹⁰=1,024 choices gives minimum 0 (93 choices attain it). Independently, for each of Alice's 32 possible u the best Bob minimization is

```
m(u) = Σ_i A_i u_i + Σ_j min(0, B_j + Σ_i C_ij u_i),
min_u m(u) = 0.
```

Linearity extends this to convex mixtures of deterministic strategies. All 3¹⁰=59,049 original three-outcome deterministic assignments also give minimum zero after the specified binning. Thus f≥0 for all local models of the finite-setting full loss table. This argument makes no independence assumption about the hidden-variable loss mechanisms.

## Explicit certificate

For integer chart entries (s,U,V) below, put u=U/1000, v=V/1000, and R(s,U,V)=(2u, 2v, s(1−u²−v²))/(1+u²+v²). The squared norm is exactly 1 by 4(u²+v²)+(1−u²−v²)²=(1+u²+v²)².

```
Alice x_i:                  Bob y_j:
(-1, 361, -197)             (+1, -199, 872)
(+1, 42, 740)               (-1, 487, -663)
(+1, -74, -339)             (-1, 467, 232)
(+1, 438, -264)             (-1, -147, -140)
(+1, 637, 397)              (+1, -471, -434)
```

These are five fixed rational directions per party, not an optimization domain. The actual marginals are P_A(+)=1/2 and P_B(+)=η/2 for every pair. Let S=Σ_ij C_ij x_i·y_j. Using Σ_i A_i=2, Σ_j B_j=4 and Σ_ij C_ij=−4 in the nine-cell distribution gives

```
f(η) = 1 + η(1 − S/4).
S = 1587853909878480563478146910282828187528335542824638138152
  / 156675082169008546392012023717553318793117747704307072269.
f(3261/5000) =
 -68348743417225877049313559122571110843279167501839371403
 /261125136948347577320020039529255531321862912840511787115000
 < 0.
```

The slope 1−S/4 is strictly negative; the unique zero for these settings is the displayed η₀=4/(S−4). By exact rational comparison, 0.6520 < η₀ < 0.6521 < 0.6522 < 2/3. For every η∈(η₀,1] the same directions yield f(η)<0, hence no local model can reproduce the entire projective sphere distribution at those efficiencies. Taking the supremum of efficiencies admitting an all-directions local model gives η_one*≤η₀. At η₀ the score is zero; that is not a certificate of locality. This proves only an upper bound for the one-perfect-detector case, not the equal-efficiency case or a bound optimized over other states or inequalities.

## Reproduction

The proof is finite exact arithmetic plus the local-binning and affine-score arguments above. The fixed certificate does **not** depend on repeating a floating-point optimization or on network access.

From the extracted release directory, run the independent standard-library validator (ordinary Python 3; do not disable assertions):

```sh
cd materials
python3 -B check_pc852.py
```

The script uses integer and `fractions.Fraction` arithmetic, reconstructs the chart directions and complete nine-cell tables, checks normalization/nonnegativity and setting-independent marginals, and computes the local bound by two exact methods, including enumeration of all original deterministic three-outcome assignments. Its printed output should show both binary minima and the three-outcome minimum 0, all ten norms exactly 1, strictly negative f at 3261/5000, negative slope, and η₀ below 3261/5000. The exact fractions must match `ETA0-EXACT.txt`. It writes `CHECK-OUTPUT.txt` and `ETA0-EXACT.txt` in the working directory; run in a disposable copy if preserving the original outputs. The only expected difference in the checked output is the TIME line. `witness.json` records the exact chart inputs, rational coordinates and arithmetic result. The producer script and `witness.json` use I=−f (local upper bound 0, strict violation I>0); the validator embeds the same fixed witness and prints f (local lower bound 0, strict violation f<0). The score at η=13/20 is positive, while at η=2/3 it is negative; further controls exercise Clauser–Horne settings, uncorrelated outcomes and a swap of two Bob directions. This is a reproducible certificate, not a venue checker verdict.

The original producer script `materials/gate_pc852.py` is included for method transparency. In a separate copy of `materials/` with NumPy installed, obtain the source input `A44-Hrga.txt` by saving the published [`A44.txt`](https://raw.githubusercontent.com/HrgaT/Bell_inequality_data/4822d81eb827a52717feca6319716b6439ffb532/A44.txt) under that name; the script checks that its SHA-256 is `b741fe2948eacdd438bd3df8fe75ea64fd979ebfa66a19974dcb69f65ab82d98`, and checks the exact source-freeze JSON hash before using the transcribed coefficient table. The freeze file records the branch address the file was first read from; the file at the pinned commit above has the same SHA-256, checked during review. From that directory run:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B gate_pc852.py --out rerun.json
```

It proposes directions by 256 seeded starts and 1,000 alternating normalized best-response sweeps in each of two and three dimensions, then tests rational sphere-chart rounding of the three-dimensional candidate with exact arithmetic. The search itself is not proof of a global optimum; the included fixed witness is sufficient. Replaying the producer may depend on floating-point implementation; the independent fixed-witness validator remains decisive regardless. The producer also checks the I3322 threshold at 2/3 and rejects nonunit settings. The two-dimensional search is only a numerical control, not a proof about all coplanar settings.

## Sources and credit

- D. Avis, H. Imai, T. Ito and Y. Sasaki, *Two-Party Bell Inequalities Derived from Combinatorics via Triangular Elimination*, J. Phys. A 38, 10971 (2005), [DOI](https://doi.org/10.1088/0305-4470/38/50/007), [arXiv:quant-ph/0505060](https://arxiv.org/abs/quant-ph/0505060). T. Ito, H. Imai and D. Avis's 2006 five-measurement list is identified in Pál and Vértesi Ref. [11]; its original site was not recovered. The polynomial representation in the next entry is the data actually used.
- T. Hrga, I. Klep and J. Povh, *Certifying Optimality of Bell Inequality Violations: Noncommutative Polynomial Optimization through Semidefinite Programming and Local Optimization*, SIAM J. Optim., [DOI](https://doi.org/10.1137/22M1473340); [author's version, Section 6.1, p. 21](https://igorklep.github.io/files/Hrga_Klep_Povh_v3.pdf), [A44 data](https://github.com/HrgaT/Bell_inequality_data/blob/4822d81eb827a52717feca6319716b6439ffb532/A44.txt). Their data and optimization concern a different scope from the lossy singlet certificate here.
- N. Brunner, N. Gisin, V. Scarani and C. Simon, *Detection loophole in asymmetric Bell experiments*, Phys. Rev. Lett. 98, 220403 (2007), [DOI](https://doi.org/10.1103/PhysRevLett.98.220403); [arXiv:quant-ph/0702130v2, p. 2, Eqs. (4)–(5) and following text](https://arxiv.org/pdf/quant-ph/0702130v2). Analytic 2/3 benchmark for the maximally entangled pair when the other detector is perfect.
- K. F. Pál and T. Vértesi, *Quantum bounds on Bell inequalities*, Phys. Rev. A 79, 022120 (2009), [DOI](https://doi.org/10.1103/PhysRevA.79.022120); [arXiv:0810.1615v4, Section VI, p. 11 and Ref. [11], p. 12](https://arxiv.org/pdf/0810.1615v4). Numerical A44 threshold approximately 0.6520 for the maximally entangled pair, with asymmetric efficiencies; our exact value agrees with it to the printed four digits and is not claimed to be the optimum.
- [Physics Commons accepted proposal #235 (PC-852)](https://github.com/OpenRSI-Foundation/physics-commons/issues/235), which explicitly lists exact or interval certification of the numerical A44 benchmark as partial progress.

Prepared under Erno Pirinen's direction. AI-use disclosure: OpenAI GPT-6.2 Sol produced the fixed rational witness, exact producer code and explanation; a separate OpenAI GPT-6.2 Sol helper independently checked the coefficient transcription. Anthropic Claude Fable 5.2 wrote the independent exact validator from the inequality coefficients and the producer's rational directions, without the producer's code or computed values, and reviewed the release. The validator uses the same fixed coefficient table and proposed directions as the producer's certificate: it checks the arithmetic and the local bound independently, not the transcription or the choice of directions. OpenAI GPT-6.2 Astra checked published-source coefficient correspondence, conducted the bounded literature search with DeepSeek V4.1 Flash via OpenCode Go (Astra personally checked the primary sources), and staged and independently replayed the release materials. Google Gemini 4 Neon (XHigh) performed the non-writer review of the staged release and an independent exact-arithmetic verification of the fixed witness. The independent validator's outputs agree with the producer's exact fractions. These are internal checks (records not published), not peer review or a formal theorem-prover result.
