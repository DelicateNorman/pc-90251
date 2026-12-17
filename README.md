# PC-90251 · The center of triangle fragmentation

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2489) · [Proof PDF](proof.pdf) · [Source and references](submission/proof.md) · [Work log](log.md) · [Redacted dated records](trace/actions.jsonl)

The proposed expansion holds for real weights through all even sizes. Formula (1) determines every coefficient exactly, including B ≈ −0.7154614481. The error in log(c_n/c_*) is o(1/n). Randomly tagging pair components identifies the two combinatorial weights with separate spectral contributions to a cubic GOE moment. The two logarithms are individually interpolated from integer dimensions. See §2 for the dependency on our [prior phase estimates](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/bec3c23dd6b145346e03acd467f4d2f4b86c0091/foam/phase.md).

## Optional diagnostics

Run from here with Python 3.12.3, SymPy 1.14.0 and mpmath 1.3.0, with assertions enabled:

```sh
python3 -B submission/loop.py
python3 -B submission/maps.py
python3 -B submission/center.py
python3 -B submission/verify.py
```

[Recorded output](check_output.txt). The loop recursion and independent labelled polygon counts agree on the twelve coefficients. The tag checks compare the full polynomial with the Hermite expansion. The last program uses unexpanded gamma factors and numerically located stationary points to check the resulting formula. Sizes in those tests are parameters in asymptotic expressions, not exact evaluations of the finite gluing sum. These checks do not bound the unknown finite-size remainder. The proof is analytic and requires expert review.

Rebuild with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, cross-checks and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
