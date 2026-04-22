# AI Use Workflow — Public Disclosure

This document describes how AI assistance was used in this research project.
It supplements the *Declaration of AI Use* section in the paper.

## Tool used

**Claude** (Anthropic, claude-sonnet-4-6 / claude-opus-4-6) via the Claude Code
CLI, accessed through a standard API subscription.

## Scope of AI assistance

| Activity | Human role | AI role |
|----------|-----------|---------|
| Research design | Designed study, defined stages, approved all decisions | Summarised prior literature on HGO model and identifiability methods on request |
| Mathematical derivation | Verified all equations independently | Assisted with LaTeX formatting; flagged sign conventions |
| Code implementation | Reviewed all code, ran all simulations, interpreted all outputs | Generated Python code for analysis stages (Sobol, recovery, profile likelihood, FE post-processing, figure generation) under explicit direction |
| Data processing | Verified outputs, chose filter criteria | Implemented data loading, filtering, and conversion logic |
| OpenRadioss setup | Debugged solver issues, verified outputs | Assisted with deck format after human-provided format documentation |
| Writing | Wrote all manuscript text; AI suggestions reviewed and revised or rejected | Produced first drafts of some sections and reference lists on request |
| Repository setup | Reviewed all files, made all commits, owns the GitHub account | Generated file templates and setup scripts under explicit direction |

## Oversight mechanisms

- Every code module was read and manually reviewed before inclusion in results.
- All numerical outputs were independently verified (analytically where possible,
  and against published values for the Goh 2018 dataset).
- All AI-generated text was either substantially rewritten or explicitly verified
  before inclusion in the manuscript.
- The research questions, experimental design, and interpretations are entirely
  human-originated. AI was not used to generate hypotheses or interpret findings.

## What AI was NOT used for

- Formulating the research question or study design
- Making decisions about which results to report
- Interpreting what results mean scientifically
- Reviewing the manuscript from the perspective of a domain expert

## Transparency rationale

The biomechanics community is developing norms around AI-assisted research.
We disclose the workflow above because:

1. Researchers reusing this code should understand how it was generated.
2. Transparency about AI assistance is a prerequisite for meaningful peer review.
3. The workflow (human-directed, AI-assisted coding) is likely to become common —
   documenting it contributes to establishing community norms.

## Questions

If you have questions about this workflow, please contact the corresponding author
(see README.md).
