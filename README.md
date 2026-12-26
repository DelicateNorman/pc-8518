# PC-8518 — Exact chromatic-root radii at coranks four through seven

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Selected timestamped actions](trace/actions.jsonl)

For each $k=4,5,6,7$ the maximum of $|q-1|$ for a chromatic root at corank $k$ is attained precisely by graphs having $K_{2,k+1}$ as a block. At the same corank all graphs without that block satisfy strict upper bounds $7/3,8/3,40/13,17/5$, respectively. The result holds without a vertex bound. It leaves the uniform assertion for all $k\ge4$ unresolved.

## Reproduction

From this directory, using Python 3.10 or later and GNU C++17 with signed 128-bit integers, run

~~~sh
sh run.sh
~~~

This uses the Python standard library and g++. It regenerates the reduced graphs in a temporary directory, then checks all cases and deletes the temporary files. A failing assertion, compiler error or unsolved branch causes a nonzero exit. Compare the output with [verification.txt](verification.txt).

* [ears.py](submission/ears.py) generates the reduced graphs by adding paths.
* [verify.cpp](submission/verify.cpp) performs the integer coefficient bounds and exhaustive case splits for three or more vertices.
* [theta.py](submission/theta.py) treats two vertices and checks the extremal radius intervals.

For additional checks run

~~~sh
sh run.sh audit
~~~

This reruns the proof and appends [audit.txt](audit.txt) to the expected output. [rows.py](submission/rows.py) uses four processes for a second graph enumeration by degree sequence. [audit.cpp](submission/audit.cpp) compares coefficients with full subset inclusion-exclusion on all kernels through corank six and a specified sample at seven, and tests incorrect coefficients and an invalid disk bound.

To typeset the proof with Pandoc and pdfLaTeX, run

~~~sh
pandoc submission/proof.md --number-sections -s -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.pdf
~~~

Tools included OpenAI Codex (gpt-6.3-astra high), Python, NumPy, SymPy, python-flint, GNU C++, Pandoc, pdfLaTeX, Poppler, GitHub tools and web search.
