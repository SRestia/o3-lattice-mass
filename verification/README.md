# Verification record

This page summarizes the internal verification behind the release of 21 December 2026.

- **Authorship.** GPT (OpenAI) wrote the manuscript. Claude (Anthropic, Opus 5.5) wrote no part of it and reviewed it in three rounds, each run in fresh sessions.
- **External inputs.** The results cited from [O3], [Pole] and [Sharp] are OpenAI preprints and are not peer reviewed. Their statements and hypotheses were compared with the way this paper uses them. Their proofs were not re-checked.
- **Numerical checks.** The reviewers ran some numerical checks to look for errors. These checks do not replace any analytic argument.

## Review rounds

| Round | Object | Reviewers | Verdict |
| --- | --- | --- | --- |
| R1 (21 Dec, 01:40–02:10) | First complete draft | Claude lead + 10 sub-reviewers | Not accepted. The local transformation (II) had no in-paper proof for the sphere with a real lift. The first concrete gap was the far-field failure bound, the $S^2$ analogue of [O4] (7.17). The second half of the chain (shooting, terminal comparison, two seams and two lengths, paired spectrum, scalar constants, finite shift, final constant) was rebuilt and held. |
| R2 (21 Dec, 03:19–03:59) | New proof of (II) | Claude lead + 9 sub-reviewers | (II) holds conditionally. No error was found. Eight gaps were listed, all judged fillable. |
| R3 (21 Dec, 05:19–06:00) | Whole paper: main text and 11 appendices | Claude lead + 10 sub-reviewers | **Minor revision, then accept.** No fatal error, and no step that needs a new lemma, an added hypothesis or a weaker conclusion. All R2 gaps were closed. |
| Revision check (21 Dec) | Revised manuscript (about 90 changed lines) | Claude | The ten minor revisions are present and change no statement used downstream. |

## R3 coverage

| Part | Sub-review | Verdict | Checked by hand (sub-reviewer or lead) |
| --- | --- | --- | --- |
| Appendix A (reflection orbits, contraction) | 01 | Minor revision | The full reflection orbit is a single label, so the cancellation precedes any norm. $C_{\rm iso}$ is fixed before $L$, and the count is over $L^2$ fine anchors. Exponent bookkeeping of the closing estimate. |
| Appendix B (finite rings and the bulk) | 02 | Minor revision | Local correspondence lemma: descendants of long records stay long. Seams cancel by $q_x\mapsto\epsilon_xq_x$. Full-kernel replacement error. |
| Appendix C (exchange of order, covering) | 03 | Minor revision | Dominating function. Logarithm taken only of the empty-list background. Output cap $e^{-2p^{3/10}}\le\omega_{j-1}$. The chain $e^{-F_h}\le L^{-h}$. |
| Appendices D and K (free kernels, local integration) | 04 | Minor revision | Four kernel identities along the comparison path. Threshold for $L$ independent of $L$. Far-field failure certificates for every failure class. Joint tail bound for overlapping read sets. |
| Appendix E (initial heat strips) | 05 | Minor revision | Initial stiffnesses $b(r^{-1},r,R^{-2}r^{-1},R^{-2}r)$, re-derived independently by the lead. $U_N=O_L(1)$. |
| §§4.1–4.2 (continuity, shooting) | 06 | Minor revision | Recursion for $z_h$. The outward normal component is positive. Continuity of the boundary map, and the degree argument. |
| Appendix G (ordinary trajectory, spin identification) | 07 | Minor revision | Every cited statement checked against the source text. $m(\beta)=aE_\infty$. Inequality (III). $\kappa_\infty=-\gamma/(2\pi)$, consistent with the universal two-loop coefficient. |
| Appendix T and §4.3 (two seams, two lengths) | 08 | Minor revision | The odd projection is a sum of nonnegative terms, so comparisons stay within one sector. The constant in $e^{-c\beta+Ct}$ does not depend on $\beta$. Zero-mode doubling. Trace doubling. |
| Appendix S §§S.0–S.4 (paired spectrum, heat trace) | 09 | Minor revision | Three- and four-body exchange tables and residue cancellation (SymPy). Open–closed continuation from the large-circle end. Errors uniform in the particle number. |
| Appendices P, S.5, H and §§5–6 | 10 | Accept | Scalar equation solved independently up to $B=1200$. Maximizers lie in the band without a circular step. The bound $O(1/W)$ is uniform in $b$. $J,U,V$ computed to 30 digits. Final constant. |

**Checked only at the level of structure.** Some estimates were reviewed for their structure but not line by line:

| Appendix | Estimates |
| --- | --- |
| A | the counting constants (A17)–(A20), (A26) |
| B | term-by-term bijections in B.2 |
| C | footprint radii in C.1; exponents of C.6.2 |
| D | (D13)–(D18) |
| E | dyadic path tails; (E.10)–(E.11); §§5, 7 |
| H | tails, co-rotation, aliasing constants |
| K | (K6)–(K8), ratio chains, §7.3 |
| S | analytic details of S.1.2–S.1.3; Laurent extraction in S.4.1 |
| T | filling details of T.4.1; forest counts in T.6 |

## Scope of the statement

The paper uses the periodic thermodynamic limit state, equivalently the free-boundary limit in square boxes. Proposition 2.1(i) of [O3] gives existence and uniqueness of the periodic plane limit, so the dyadic exhaustion used in the paper loses no generality. The paper makes no claim of uniqueness among all DLR states. Neither the problem statement nor CEPS asks for one.

## Prior-art search

On 21 December 2026, three independent searches looked for an earlier proof or claim of the exact asymptotic (Claude, GPT-6.3 Astra, Gemini). Each covered arXiv, the `openai/math` repository and its commit history, AI-mathematics preprint platforms, GitHub, blogs and MathOverflow.

- **All three:** *no prior art found* for a rigorous proof, or a public claim of one. Claude and Gemini reported before the release of version 1.0, GPT-6.3 Astra shortly after.
- **The formula itself:** Astra points out that it has been public since 1994. It is the CEPS form of the HMN prediction, which this repository credits throughout.

The nearest items were all different statements:
- OpenAI's exact asymptotic for O(4);
- the qualitative exponential decay of Ding–Huang–Yang ([arXiv:2611.04908](https://arxiv.org/abs/2611.04908), v2 of 16 December 2026);
- a Zenodo record on O(4) without an explicit constant.

## Files

| File | Contents |
| --- | --- |
| [R3-独立终审结论.md](R3-独立终审结论.md) | Final review report (Chinese) |
| [R3-核实记录.md](R3-核实记录.md) | Lead reviewer's log of the sub-reports (Chinese) |
| [修订与复验记录.md](修订与复验记录.md) | GPT's note on the ten revisions, with line locations (Chinese) |

The sub-reports and their check scripts are kept in the project workspace and are not published.
