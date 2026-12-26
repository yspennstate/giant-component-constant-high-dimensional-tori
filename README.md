# The constant in the supercritical giant-component problem for percolation on high-dimensional tori

Zenodo: [doi:10.5281/zenodo.24984935](https://doi.org/10.5281/zenodo.24984935) (all versions).

Yitzchak Shmalo

Open Problem 13.2 of Heydenreich and van der Hofstad asks, for bond percolation on the torus Z_n^d with d > 6 at p = p_c(1 + eps), eps = o(1) and eps >> V^(-1/3), to prove that the largest cluster satisfies |C_1|/(eps V) -> c and the second largest |C_2|/(eps V) -> 0 in probability, and to identify c with the right derivative of theta at p_c(Z^d). We show, in every dimension d >= 2 and for nearest-neighbour and spread-out tori, that if the first limit holds for all such sequences, or only for those above an arbitrary threshold a_n -> 0, then theta(p_c) = 0, theta is right-differentiable at p_c, and c = p_c theta'_+(p_c). Since c >= 1 and p_c < 1, the constant is never theta'_+(p_c) itself. Conversely, there is a threshold a_n -> 0 above which |C_2| = o(eps V) holds and the first limit holds if and only if theta(p_c) = 0 and theta'_+(p_c) exists. Combined with the theorem of Blanc-Renaudie and Nachmias near the scaling window, Open Problem 13.2 in high dimensions is equivalent to the identity theta'_+(p_c) = 2/(A_1 A_2), where A_1 and A_2 are their subcritical susceptibility amplitudes, together with concentration in an intermediate range of eps. Existence of theta'_+(p_c) and the intermediate range remain open.

`main.tex` and [`main.pdf`](main.pdf) are the paper. The scripts in `code/` (`diagonal_check.py`, `mean_field_constants.py`) produce the files in `data/`; each remark in the paper that quotes a number names the script behind it.
