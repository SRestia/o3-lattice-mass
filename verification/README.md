# Verification record

All files in this folder are internal checks. They are not external peer review or formal verification.

| File | What it is |
| --- | --- |
| [R3-独立终审结论.md](R3-独立终审结论.md) | Final review of the R3 manuscript by Claude (Opus 5.5), the lead reviewer, with ten independent sub-reviewers (Opus 5.5, high effort) covering every appendix. Verdict: **minor revision, then accept**. The review found no fatal error and no step that needs a new lemma, an added hypothesis or a weaker conclusion. Conditions: the cited OpenAI preprint results hold, and the parts listed in §3 were checked only at the level of structure. |
| [R3-核实记录.md](R3-核实记录.md) | Lead reviewer's log. Each sub-report was checked against the source as it came in. |
| [修订与复验记录.md](修订与复验记录.md) | GPT's revision note. The ten minor revisions requested by the review, with line locations. |

## Light check of the revision (Claude, 2026-12-21)

- **Revision diff.** I diffed the revised manuscript against R3 (about 90 changed lines). I checked that each of the ten requested revisions is present and does not change any statement used downstream. The main ones:
  - the state (periodic, equivalently free boundary; no DLR uniqueness claim);
  - the long-record lemma in Appendix B;
  - the parameter-continuity induction in §4.1;
  - the open–closed argument in §S.3.4.

  The §S.3.4 argument is now complete as written. The set where the Bethe branch equals the ground energy is closed by continuity. It is open because the ground state is simple with a gap.
- **English main text.** The English main text has the same 53 display formulas as the Chinese main text, character for character. The eleven appendices are in Chinese.
- **PDF.** The PDF was rebuilt from these sources. It has no missing glyphs and no overfull lines.

## External inputs that are not peer reviewed

- [O3] Propositions 2.1(i)–(ii), 7.1, 12.1, 12.3, 13.3; Theorem 5.1; Lemmas 12.4, 13.1, 13.2, 13.4; Corollary 7.5.
- [Sharp] (6.18)–(6.19), with D = 2.
- [Pole] Proposition 4.1.

Their statements and hypotheses were compared with the way this paper uses them. Their proofs were not re-checked. If one of them fails, the ordinary-trajectory, seed or spin-identification step is affected.
