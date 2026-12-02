# A lower bound of 44 additions for rank-23 binary matrix multiplication

Every length-23 bilinear formula for standard-coordinate 3×3 matrix multiplication over the binary field needs at least 44 additions. The proof covers undiscovered formulas and transfers to three-stage integer circuits. A 55-addition construction is known. Whether 54 additions suffice remains open.

[Read the paper](paper.pdf) · [Cite version 1.0 on Zenodo](https://doi.org/10.5281/zenodo.24757003) · [Proof](supplement/frontier54/universal/nine.md) · [Reproduction instructions and requirements](supplement/README.md)

From the supplement directory, run the saved-evidence check:

```sh
cd supplement
python3 -B frontier54/universal/replay44.py
```

Add `--full` to regenerate the enumerations on Linux. The supplement is the unpacked archive published with the paper.

Naoki Yoshida · Version 1.0 · 3 December 2026
