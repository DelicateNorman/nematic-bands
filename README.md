# How many isolated shear bands?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) — proposers, 50% each, including equal supervision and computing resources.

[Research note](proof.pdf) · [Source](proof.md) · [Selected technical checks](trace.jsonl)

The question is the global count of continuum half-profiles (1). Sections 4–10 give our partial analytical result for review. The threshold location and the global count are not certified.

## Reproduce

Use Python 3.12 with NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0 for the tested setup. Run in this directory, without disabling assertions. No downloads or primary data are required once the packages are installed.

```sh
python identities.py
OPENBLAS_NUM_THREADS=1 python branch.py
OPENBLAS_NUM_THREADS=1 python tensor.py
OPENBLAS_NUM_THREADS=1 python weak.py
OPENBLAS_NUM_THREADS=1 python survey.py
```

- **identities** compares the two tensor products with the reduction, verifies the angular and radial terms and checks the center expansion. For the low core the order-epsilon correction in the first coordinate solves the transverse variational equation. The script checks an explicit solution with prescribed angular momentum and zero initial derivative. It rejects a vorticity sign flip, a transposed passive stress entry and an incorrect radial coefficient. The rational upper bound must be below 84.
- **branch** reports endpoint distance, center and local maximum activity (D), then center, activity and initial slope (B). Check the trend with endpoint distance. The B rows include sampled sign and amplitude checks.
- **tensor** is independent of branch.py. The four diagnostics after degree and endpoint distance are center, activity, curvature and maximum absolute discrete residual. It uses complex-step derivatives of the matrix stress and the derivative of the outgoing linear condition with respect to activity. Look for activity about 0.27683811 and curvature about -36.64. Discretization and truncation error are not bounded by a small discrete residual.
- **weak** solves at fixed activity, printing epsilon and the pairs in (2) after scaling to finite limits. An early experiment at fixed distance 42 and center 0.010 even returned negative activity. The natural length diverges at weak activity. We switched to an endpoint at 24/epsilon, separate inner and outer meshes joined once, and a matched initializer after a simpler guess exhausted the adaptive grid. The limiting coefficients come from quadrature, not a fit.
- **survey** tries 48 combinations per activity, including a second dip in amplitude and an angular excursion. It uses a finite endpoint at 18/sqrt(a), clusters by center and slope rounded to four decimals and filters out tiny slopes (at most 1e-5), nonpositive centers and sampled sign/size failures. These filters can miss solutions. The attempts are neither independent samples nor a cover.

| activity | groups passing | filtered attempts | unresolved attempts |
|---:|---:|---:|---:|
|0.125|2|1|26|
|0.235|2|0|29|
|0.276|2|0|30|
|0.278|0|1|47|
|0.320|0|5|43|
|0.600|0|10|38|

The counts are one run, sensitive to the numerical environment. The unresolved cases say nothing about nonexistence. Even the retained groups are only finite-interval approximations. See Section 12 for what a disproof would require.

## Priority and scope, 26 December 2026

The problem grew out of reading [Zhenlu Cui](https://arxiv.org/abs/2612.13780), v1 (7 December). The author explicitly motivates finding a closed form for the isolated-band fold. We instead ask for a count at **every** activity, including the nearly melted branch and any other positive-shear profiles. The preprint reports periodic continuation, with data and code on request at this version. We built our own computations from the equations.

Alongside the sources in the note, we checked [confined flow onset](https://arxiv.org/abs/2609.20786) and [channel reversals](https://arxiv.org/abs/2512.07047), which concern different stability and dynamical questions. Searches included Crossref, DataCite, the OpenAlex record for Cui, the Physics Commons catalogs and GitHub issues. Terms included active nematic, kink, shear band, heteroclinic switching and Beris–Edwards. We did not find this global count or a proof. Coverage is incomplete, particularly for fresh preprints; some search endpoints rate-limited requests.

To rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

Tools: OpenAI Codex (gpt-6.3-astra xhigh) for research, mathematical development, writing, code and checks. The JSONL contains selected tool outputs with summaries and timestamps, including discarded trials; it is not a full transcript.

Text and data: CC BY 4.0. Code: Apache-2.0.
