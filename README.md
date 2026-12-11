# Norm convergence of ergodic averages with one polynomial iterate and several multiplicative actions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25106841.svg)](https://doi.org/10.5281/zenodo.25106841)

Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25106841

## Abstract

Charamaras, Koutsogiannis and Tsinas conjectured that for commuting invertible measure-preserving maps T_1, …, T_k, commuting finitely generated multiplicative actions S_1, …, S_ℓ and integer polynomials p_1, …, p_k, the averages of T_1^{p_1(n)}F_1 ⋯ T_k^{p_k(n)}F_k · S_{1,n}G_1 ⋯ S_{ℓ,n}G_ℓ converge in L^2. We prove the case k = 1: for one invertible measure-preserving map T, any integer polynomial p and any number ℓ of commuting finitely generated multiplicative actions, the averages converge in L^2, with no commutation assumed between T and the multiplicative actions. When p is not constant, the limit depends on the first function only through its projection onto the closed span of the eigenfunctions of T whose eigenvalues are roots of unity. The proof extends an orthogonality lemma of Charamaras to several multiplicative actions and applies the convergence theorem of Charamaras, Koutsogiannis and Tsinas along residue classes.

## Files

- `polynomial-iterate-multiplicative-actions.tex`, `polynomial-iterate-multiplicative-actions.pdf`: the paper.
- `check_mixed.py`: checks with Python 3 and its standard library, in exact arithmetic and for small cases, the identities used in the proofs: the variance identity for the prime-divisor count, the leading coefficient of p(q_1 m) − p(q_2 m), the reduction of a residue class to a reduced class, the inclusion–exclusion identity for the residue character ρ with modulus up to 60, and the average in Remark 1.2(a).
- `CHECK.log`: the output of `python3 check_mixed.py`.

No computation is needed for the proofs.
