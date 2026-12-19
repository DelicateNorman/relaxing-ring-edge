# Relaxation of a planetary ring gap

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computational resources. 19 December 2026 UTC.

[Proof for review](proof.pdf) · [source](proof.md) · [research log](log.md) · [32 selected research tool events](trace.jsonl)

If material is added far enough outside a moon-cleared gap, does the edge return to its old position with a displacement proportional to the added mass divided by the square root of time? We fix one density-dependent relaxation model. We obtain the linear law and a static response formula. Global nonlinear evolution and the displacement law for each small fixed perturbation are the question.

![Left: finite jump and exterior minimum. Right: absolute error of scaled linear displacement transform relative to its predicted limit, for three initial perturbations.](edge.png)

## Reproduction

Tested with CPython 3.12.3, SymPy 1.14.0, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1.

```sh
python -B verify.py
python -B audit.py
```

- [Symbolic and interval checks](check_output.txt): jump and entropy flux, conjugation, bulk damping, constant-viscosity exponent and bounds for the steady constants. The interval program encloses the infinite spatial endpoint using a compact variable. See §§3 and 13 for the remainder justification.
- [Independent diagnostics](audit_output.txt): three deliberately bad jumps, direct spatial integration, a static finite difference, and a density/flux ODE test of the transform on the positive real axis. Column one is minus the base-ten logarithm of the transform parameter. The other columns show scaled displacement for a unit mass, a zero-net-mass rearrangement and pure flux, followed by the largest change on moving the outer cutoff. These are floating-point diagnostics.
- The linear theorem needs the analytic arguments in §§5–11, in particular estimates off the real axis. Neither script checks a general nonlinear answer. Review its free-boundary estimates separately.

To rebuild the diagram and PDF use Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
