# RG
Real Space renormalization group approach to 1D ising model
#
This project originally has been created by me in autumn 2019 during intership in INTiBS, PAN, Wrocław under prof. Józef Sznajd supervision, as exercise in use of Wolfram Mathematica and renormalization group thechnics in statistical mechanics. This repository recreates it in C with [CymCalc](https://github.com/MicSier/CymCalc), as a Jupyter notebook for the C kernel of [HJKernel](https://github.com/MicSier/HJKernel).
#
Author gives no guarantees for presented code.

## Contents

- `rsrg1dissing.nb`: the original Mathematica notebook (1D chain with nearest and next-nearest neighbour couplings).
- `rsrg_ising.ipynb`: the same calculation in C, cell by cell, with its outputs (version 2): the decimation and the
  recursion relations typeset, the RG flow as a field of steps in the $(j_1, j_2)$ plane with a few trajectories, and
  the heat capacity, plotted against the exact solution and the Mathematica notebook's values.
- `cymcalc.h`: CymCalc, a single header, copied from [MicSier/CymCalc@4f8f638](https://github.com/MicSier/CymCalc/tree/4f8f638bda015b6f3cf862101f482a574fea2e87).

## Running the notebook

You need Jupyter, a C compiler and GMP (on Linux `apt install libgmp-dev`, on Arch `pacman -S gmp`), on Linux:
the notebook's `//%use:` lines work only there for now. TinyCC (`tcc`) makes cells build faster. Build and
register HJKernel's C kernel. The notebook draws its RG flow with `hj_quiver`, so it needs HJKernel's `main` from
[d5f40d0](https://github.com/MicSier/HJKernel/commit/d5f40d09ced319a7454c341f10fe2dd9e8a9ade6)
([MicSier/HJKernel#21](https://github.com/MicSier/HJKernel/pull/21), 9 December 2026) on:

```sh
git clone https://github.com/MicSier/HJKernel && cd HJKernel
cc -o nob nob.c && ./nob install
```

Then open `rsrg_ising.ipynb` in JupyterLab from this directory and choose the C kernel. In the first code cell,
`//%use: gmp` loads GMP, `//%use: cymcalc.h impl=CYMCALC_IMPLEMENTATION` builds CymCalc's implementation once
(kept in `~/.cache/hjkernel`), and `//%cflags: -I.` lets cells find `cymcalc.h` here. HJKernel's test suite runs
this notebook when RG is cloned next to it and checks that it reproduces the stored outputs.
