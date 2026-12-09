# RG
Real Space renormalization group approach to 1D ising model
#
This project originally has been created by me in autumn 2019 during intership in INTiBS, PAN, Wrocław under prof. Józef Sznajd supervision, as exercise in use of Wolfram Mathematica and renormalization group thechnics in statistical mechanics. This repository recreates it in C with [CymCalc](https://github.com/MicSier/CymCalc), as a Jupyter notebook for the C kernel of [HJKernel](https://github.com/MicSier/HJKernel).
#
Author gives no guarantees for presented code.

## Contents

- `rsrg1dissing.nb`: the original Mathematica notebook (1D chain with nearest and next-nearest neighbour couplings).
- `rsrg_ising.ipynb`: the same calculation in C, cell by cell, with its outputs: the recursion relations, the RG flow
  and the heat capacity, plotted against the exact solution and the Mathematica notebook's values.
- `cymcalc.h`: CymCalc, a single header, copied from [MicSier/CymCalc@20f22f1](https://github.com/MicSier/CymCalc/tree/20f22f1e3ebbc7f7eabf156a814bc472b5d41be6).

## Running the notebook

You need Jupyter, a C compiler and GMP (on Linux `apt install libgmp-dev`, on Arch `pacman -S gmp`), on Linux:
the notebook's `//%use:` lines work only there for now. TinyCC (`tcc`) makes cells build faster. Build and
register HJKernel's C kernel; the notebook needs HJKernel's `hj_plot.h`, so HJKernel's `main` from
[MicSier/HJKernel#20](https://github.com/MicSier/HJKernel/pull/20) (December 2026) on:

```sh
git clone https://github.com/MicSier/HJKernel && cd HJKernel
cc -o nob nob.c && ./nob install
```

Then open `rsrg_ising.ipynb` in JupyterLab from this directory and choose the C kernel. In the first code cell,
`//%use: gmp` loads GMP, `//%use: cymcalc.h impl=CYMCALC_IMPLEMENTATION` builds CymCalc's implementation once
(kept in `~/.cache/hjkernel`), and `//%cflags: -I.` lets cells find `cymcalc.h` here. HJKernel's test suite runs
this notebook when RG is cloned next to it and checks that it reproduces the stored outputs.
