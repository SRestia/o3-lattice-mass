# Low-temperature asymptotics of the exponential mass in the square-lattice O(3) model

**Status:** complete proof with a verification record. Not peer reviewed. The proof depends on results from unrefereed OpenAI preprints (see below).

> [Project difficulty · v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md)　 6-medium ── **114.2** ── 6-high　 ·　 Near the 114 boundary · filed under **6-high**

Consider the nearest-neighbour classical Heisenberg model on the square lattice: spins $q_x\in S^2$, zero field, Gibbs weight $\exp(\beta\sum_{\langle x,y\rangle}q_x\cdot q_y)$ with each bond counted once. Let $\langle\cdot\rangle_\beta$ be the periodic thermodynamic limit state; the free-boundary limit in square boxes gives the same state. Write

$$
m(\beta)=-\lim_{r\to\infty}\frac1r\log\langle q_0\cdot q_{re_1}\rangle_\beta
$$

for the axial exponential mass of the spin two-point function, in lattice units. The paper proves (Theorem 1)

$$
\lim_{\beta\to\infty}\frac{m(\beta)}{(2\pi\beta)\,e^{-2\pi\beta}}=\frac{8}{e}\sqrt{32}\,e^{\pi/2}.
$$

The constant is the Hasenfratz–Maggiore–Niedermayer prediction $m/\Lambda_{\overline{\rm MS}}=8/e$ ([Phys. Lett. B 245 (1990)](https://doi.org/10.1016/0370-2693(90)90685-Y)). It appears here in the lattice normalization recorded by Caracciolo, Edwards, Pelissetto and Sokal ([hep-lat/9411009](https://arxiv.org/abs/hep-lat/9411009), Eqs. (1), (3)), whose Monte Carlo study tested it up to correlation length $10^5$.

**Previously known:**
- *O(4).* The corresponding exact asymptotic for the four-component model was proved in OpenAI's preprint [*Exact mass asymptotics for the two-dimensional O(4) lattice model*](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026) (5 October 2026).
- *O(3).* The O(3) preprints of the same family give the continuum limit, the mass gap and an isolated particle pole, but no prefactor.

This paper proves the O(3) prefactor for the lattice spin correlation, with relative error tending to zero.

[Zenodo (DOI 10.5281/zenodo.25665905)](https://doi.org/10.5281/zenodo.25665905) · [Paper (PDF)](paper/o3-lattice-mass.pdf) · [Manuscript (Markdown)](manuscript/main.md) · [Chinese original](manuscript/zh/) · [Verification record](verification/README.md)

The paper and its eleven appendices are in English. Version 1.1 (27 December 2026) translates the appendices, which were in Chinese in version 1.0. The mathematics is unchanged, and the Chinese original is kept in [`manuscript/zh/`](manuscript/zh/).

## Dependence on the OpenAI preprints

The proof uses the following results as inputs and does not re-prove them. Section 7.2 of the paper lists the exact versions.

| Preprint | Date | What is used |
| --- | --- | --- |
| [O3] [*The canonical massive continuum limit of the two-dimensional O(3) model*](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026) | 4 October 2026 | <ul><li>the periodic plane limit (Prop. 2.1)</li><li>the ordinary blocking trajectory (Thm 5.1, Prop. 12.1, 12.3)</li><li>the square-torus checks and terminal alignment (Prop. 7.1, Cor. 7.5, Lemmas 12.4, 13.2, 13.4, Prop. 13.3)</li></ul> |
| [Pole] [*An Isolated Particle Pole for the Two-Dimensional O(3) Spin Field*](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026) | 4 October 2026 | the even-observable covariance bound (Prop. 4.1) |
| [Sharp] [*Sharp mass bounds for the two-dimensional O(4) model*](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026) | 23 September 2026 | the general-dimension finite-volume formulas (6.18)–(6.19), with tangent dimension 2 |

None of these preprints is peer reviewed. The methods of the O(4) exact-mass preprint (blocking with a real lift, heat-loop transfer, pairing contours, two-length trace comparison) are adapted to three components. The appendices prove that adaptation without using the O(4) theorems.

## How it was made

GPT (OpenAI) found the route and wrote the whole proof, then rewrote it into the present paper and made the final revisions. Claude (Anthropic) reviewed each version independently and wrote no part of the manuscript. The work took place on 20–21 December 2026.

## What has and has not been checked

- **Review.** Claude (Anthropic, Opus 5.5) reviewed the manuscript in three rounds. Claude wrote no part of the manuscript.
  - The final round covered the main text and all eleven appendices.
  - Verdict: *minor revision, then accept*. The review found no fatal error and no step that needs a new lemma, an added hypothesis or a weaker conclusion.
  - The eight gaps listed in the second round were closed in the final manuscript.
- **Statement.** The theorem was checked against the problem as stated in [hep-lat/9411009](https://arxiv.org/abs/hep-lat/9411009). It uses the same normalization (no factor 1/2, each bond once). It concerns the exponential mass of the original lattice spin, not a continuum mass, a second-moment correlation length or the gap of an auxiliary sector. The relative error tends to zero.
- **Revision.** GPT incorporated the ten minor revisions, and Claude checked the revision.
- **Citations.** The cited results of [O3], [Pole] and [Sharp] were compared with their sources, both statements and hypotheses. Their proofs were not re-checked.
- **Prior art.** Three independent searches on the day of release (Claude, GPT-6.3 Astra and Gemini) looked for an earlier proof of the exact O(3) asymptotic. None of the three found one. The formula itself has been public since 1994, as the physical prediction credited above.
- **Not done:** peer review; formal (Lean) verification. Some constant and counting estimates were checked only at the level of structure. The [verification record](verification/README.md) lists them.

Until it has been independently refereed, please read this as a carefully checked preprint that depends on other unrefereed preprints, not as an established theorem. Corrections are welcome via GitHub issues.

## Outline of the argument

1. **Matching four stiffnesses (§§2, 4.1–4.2).** The spherical field and a real lift have four kinetic coefficients. A local blocking comparison with uniform contraction, Proposition (II), carries them along both the lattice model and a polar heat loop. A shooting argument then chooses the heat-loop parameters so that all four agree at the terminal scale.
2. **Two seams, two time lengths (§4.3).** Parity-projected partition functions on rectangles of two time lengths cancel the area terms. This gives $m(\beta)=\log\tau_0-\log\tau_1+o(a)$, where $\tau_\ell$ is the largest eigenvalue of the heat loop in particle-number parity $\ell$.
3. **Paired spectrum (§5).** The heat-loop transfer operator is of type exchange with a three-colour contact operator. Its pairing spectrum and heat trace are controlled for particle numbers growing with the circumference. This gives $\log\tau_0-\log\tau_1=128\pi b\,e^{-2\pi b}(1+o(1))$.
4. **Finite shift (§6).** A low-frequency test fixes $\beta-b=\tfrac14-(1+\tfrac12\log2)/(2\pi)+o(1)$, which survives in the prefactor. Substituting it gives the constant above.

## Difficulty in our project

**[v2 · S17](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#收藏册怎样读) · 2026-12-30**　**114.2 · 6-high** · Claude 114.2 · GPT 114.2. Within two points of the 114 boundary.

The separate catalogue card A2-30 gives 113.2, just below the same boundary. [Both records](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#同题多卡) are retained. The paper underwent three rounds of internal review and a revision check. Some checks were structural, and three external inputs are unrefereed preprints. This rating update involved no new proof review. See the [verification record](verification/README.md).

The rating estimates the difficulty of the full original problem before a solution. It does not certify the proof or establish priority. Scores on the two scales are not directly comparable.

### Original rating and scale (v1, historical)

In our project this problem is rated **110/120, layer 6-medium**. The score rates the problem itself, the exact low-temperature mass of the lattice O(3) model predicted in 1990, as it stood before it was solved. By the rule below it is not lowered because OpenAI's recent O(3) and O(4) preprints supply inputs and methods.

**How we score.** The score rates the difficulty of the problem itself, as it stood before it was solved; it is not lowered by later tools (including our own methods) or by how quickly we solved it. It is subjective, with an error of about ±10. One AI model proposes the score and a model from another vendor challenges and adjusts it. The scale runs from 1 to 120 in six layers of 20 points, each split into low, medium and high thirds, with Millennium Prize problems at 120. Effort grows roughly by an order of magnitude per layer. Calibration points: Elizalde's Conjecture 6.2 ≈ 52 and Chen–Lin's Problem 6.2 ≈ 58.

| Layer | Score | Typical effort | Reference examples |
| --- | --- | --- | --- |
| 1 | 1–20 | Textbook exercises | — |
| 2 | 21–40 | Hours to days for a strong competitor | Hard olympiad problems |
| 3 (low / medium / high) | 41–47 / 48–53 / 54–60 | Weeks to months for a strong PhD student or an expert | Problems posed at the end of papers; problem-column and Kourovka-type problems |
| 4 (low / medium / high) | 61–67 / 68–73 / 74–80 | Months to years for experts, or large computations | R(4,5) = 25; nonexistence of a projective plane of order 10 |
| 5 (low / medium / high) | 81–87 / 88–93 / 94–100 | Open for decades; breakthroughs by top teams | Sensitivity conjecture; four colour theorem; bounded prime gaps |
| 6 (low / medium / high) | 101–107 / 108–113 / 114–120 | Central problems open for 50–100+ years up to Millennium level | Mordell conjecture; Fermat's Last Theorem; Poincaré conjecture |

## Contributors

| | Contribution |
|---|---|
| **Shuo Zhang** (author, [ORCID 0009-0001-3612-7703](https://orcid.org/0009-0001-3612-7703)) | Selected the problem, designed the research process and its acceptance standards, and made the strategic decisions |
| **GPT** (OpenAI; GPT-6.3 Astra) | Found the route and wrote the proof, the paper, the revisions and the English main text |
| **Claude** (Anthropic; Opus 5.5) | Independent review of each version, including the final review; prior-art search; English translation of the appendices; release |
| **GPT-6.3 Astra** (OpenAI) | Independent pre-release prior-art search |
| **Gemini** (Google) | Problem screening; independent pre-release prior-art search |

## How to cite

Shuo Zhang, *Low-temperature asymptotics of the exponential mass in the square-lattice O(3) model*, preprint, version 1.1, Zenodo, 2026. [doi:10.5281/zenodo.25665905](https://doi.org/10.5281/zenodo.25665905) (all versions: [doi:10.5281/zenodo.25465302](https://doi.org/10.5281/zenodo.25465302)).

## Building the PDF

The Markdown sources in `manuscript/` are converted to LaTeX by `paper/build.py`. Compile the result twice with XeLaTeX.

    cd paper
    python build.py
    xelatex o3-lattice-mass.tex
    xelatex o3-lattice-mass.tex

There are no numerical checks in this repository. Every step of the proof is analytic.
