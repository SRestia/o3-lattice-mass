# Low-temperature asymptotics of the exponential mass in the square-lattice O(3) model

[Manuscript (PDF)](paper/o3-lattice-mass.pdf) · [English main text](manuscript/main-en.md) · [Chinese main text and appendices](manuscript/) · [Verification record](verification/README.md)

Consider the classical nearest-neighbour Heisenberg model on the square lattice: spins in $S^2$, zero field, weight $\exp(\beta\sum_{\langle x,y\rangle}q_x\cdot q_y)$ with each bond counted once. Let $m(\beta)$ be the axial exponential mass of the spin two-point function in the periodic thermodynamic limit, in lattice units. The manuscript argues that

$$
\lim_{\beta\to\infty}\frac{m(\beta)}{(2\pi\beta)\,e^{-2\pi\beta}}=\frac{8}{e}\sqrt{32}\,e^{\pi/2}.
$$

The constant is the Hasenfratz–Maggiore–Niedermayer (1990) prediction $m/\Lambda_{\overline{\rm MS}}=8/e$, written in the lattice normalization of Caracciolo–Edwards–Pelissetto–Sokal ([hep-lat/9411009](https://arxiv.org/abs/hep-lat/9411009), Eqs. (1), (3)). Nothing in this repository is a physical discovery. What is new is a proof of the asymptotic for the lattice spin correlation, with relative error tending to zero.

**Dependencies.** The proof cites results from four OpenAI preprints, used in the versions listed in §7.2 of the paper. None of the four is peer reviewed.

| Preprint | What is used |
| --- | --- |
| [O3], 4 Oct 2026 | the periodic limit, the ordinary blocking trajectory and the square-torus checks |
| [Pole], 4 Oct 2026 | Proposition 4.1 |
| [Sharp], 23 Sep 2026 | the general-dimension formulas (6.18)–(6.19) |
| [O4], 5 Oct 2026 | methods only |

Results cited from [O3], [Pole] and [Sharp] are not re-proved here. The three-component local comparison, the finite-ring spectral computation and the lattice stiffness calibration are proved in the appendices.

**State.** $\langle\cdot\rangle_\beta$ is the periodic thermodynamic limit state, equivalently the free-boundary limit in square boxes. The paper makes no claim of uniqueness among all DLR states.

## Route

1. Match the four stiffnesses of the spherical field and a real lift between the lattice model and a polar heat loop. This step uses a local blocking comparison, proposition (II), and a shooting argument.
2. Compare parity-projected partition functions at two time lengths. This relates $m(\beta)$ to $\log\tau_0-\log\tau_1$ of the heat loop up to $o(m)$.
3. Compute that spectral gap from the paired spectrum of a three-colour contact operator, with particle number growing with the circumference. The result is $128\pi b\,e^{-2\pi b}(1+o(1))$.
4. Fix the finite shift $b-\beta$ by a low-frequency test. Steps 3 and 4 together give the constant above.

## Files

| Path | Contents |
| --- | --- |
| `paper/o3-lattice-mass.pdf` | Typeset manuscript, 170 pages: English main text, Chinese original of the main text, eleven appendices in Chinese |
| `paper/o3-lattice-mass.tex`, `paper/tex/` | LaTeX generated from the Markdown sources by `paper/build.py`; compile twice with XeLaTeX |
| `manuscript/` | Markdown sources: `main-en.md`, `论文.md`, `附录*.md` |
| `verification/` | Internal review and revision records |

## How it was made

This is AI-generated mathematical research.

- **Writing.** OpenAI GPT models developed and wrote the argument.
- **Review.** Anthropic Claude (Opus 5.5) reviewed the manuscript in three rounds, using separate sessions for each sub-review. The final round covered every appendix and concluded *minor revision, then accept*. The minor revisions are incorporated in this version.
- **Prior-art check.** Before release, three independent web searches looked for prior work (Claude, GPT-6.3 Astra, Gemini).

The internal checks are not external peer review or formal verification. Comments and corrections are welcome via issues.

Author: Shuo Zhang ([ORCID 0009-0001-3612-7703](https://orcid.org/0009-0001-3612-7703)). Licence: CC BY 4.0.
