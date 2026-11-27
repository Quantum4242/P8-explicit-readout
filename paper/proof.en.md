# An explicit half-grid readout law for the eight-site quantum walk

Research note and reproducibility certificate · 27 November 2026

## Statement and prior work

Let the Hamiltonian be the adjacency matrix of the unweighted path on eight vertices, with hopping and ℏ set to one. A single positive law on the times

$$
(2,4,5,7,9,13,15,17,20,22,24,26,28,31,32,36,39)/2
$$

makes every entry of the mean transition-probability matrix exactly 1/8. The weights are specified by a nonsingular linear system below. All exceed 27/1000. The maximum readout time of this particular schedule is 39/2.

The existence theorem and the upper bound of 17 atoms were already public in the October 4 SCOPE record. Its proof uses a measure on a curve in the phase torus and convexity to pass to actual times. Its statement explicitly leaves the numerical readout times unspecified. This note supplies fixed times, an exact definition of the probabilities, and two checkers. Optimal support size, shortest time horizon and priority of this specific protocol have not been established. [Earlier result](https://github.com/SCOPE-Science/SCOPE2026/blob/main/2026/10/04/uniform-average-mixing-on-the-eight-vertex-path-p-8--606431707242/RESULT.md)

## Spectral proof

For mode index $r=1,\dots,8$, put $v_r(j)=\sqrt{2/9}\sin(jr\pi/9)$, $E_r=v_rv_r^T$ and $\lambda_r=2\cos(r\pi/9)$. The coherence targets are $C_{rr}=1$, $C_{rs}=-1/8$ for distinct indices of equal parity, and zero otherwise. Define a 17 by 17 matrix $B$ by putting ones in its first row and $\cos((\lambda_r-\lambda_s)t_k)$ in column $k$ for each pair $r<s$, $r+s\le9$. Put $d=(1,(C_{rs}))$ in matching order. The law is defined exactly by $w=B^{-1}d$. Reflection of mode pairs preserves both gap and parity, so this covers all 28 pairs.

Let $J$ be all ones, $F$ be site reversal and $\sigma_r=(-1)^{r+1}$. In mode coordinates $C=(9/8)I-(J+\sigma\sigma^T)/16$. Since $\sum E_r=I$, $\sum\sigma_r E_r=F$, summing the entrywise products $C_{rs}(E_r\circ E_s)$ yields $(9/8)D-(I+F)/16$, where $D=\sum E_r\circ E_r$. The finite cosine sum over $r=1,\dots,8$ of $\cos(2\pi kr/9)$ equals 8 if $9\mid k$ and −1 otherwise. Applying it to the product of the two squared sines gives $D=(2J+I+F)/18$. Substitution gives $J/8$ exactly.

The spectral verifier brackets the positive roots of $x^3-3x+1$, reconstructs the spectrum and encloses every cosine using a Taylor remainder, followed by seven double-angle steps. Outward-rounded rational interval elimination certifies nonzero pivots and strictly positive weights. Normalization follows from row one. Replacing each atom by a uniform window of sufficiently small common half-width preserves invertibility and positive weights after resolving the continuous moment system.

## Independent site-basis audit

Conjugating $-iA$ by the diagonal unitary with entries $1,i,i^2,\ldots,i^7$ (using $D^*(-iA)D$) produces the real skew-symmetric tridiagonal matrix $K$ with superdiagonal 1 and subdiagonal −1. Thus $M_{ij}(t)=(e^{tK}_{ij})^2$. Starting with each diagonal projector $X_j$, evolve by $L(X)=KX-XK$. Its diagonal entries at time $t$ are the transition probabilities. Odd commutator powers have zero diagonal because each multiplication by $K$ reverses the checkerboard parity of matrix support.

Stack the eight evolving projectors into a single vector $V$. Write $S=L^2$ acting on each block and $P$ for diagonal extraction in all blocks. In exact integer arithmetic the 17 projected vectors $PV,PSV,\ldots,PS^{16}V$ have rank 17. The 18 unprojected vectors through $S^{17}V$ also have rank 17. Consequently the span of the first 17 unprojected vectors is invariant under $S$ and contains the entire even series. Appending the uniform 64-vector to the 17 projected columns leaves their rank unchanged. The pivot coordinates of the transposed projected matrix therefore determine both each mixing vector and the target injectively in this same subspace.

On those 17 coordinates build the site-probability matrix $B_s$ with columns indexed by the prescribed times. Our independent checker forms a rational approximation $B_0$. It truncates $e^{tK}$ after degree 240. Orthogonality of $e^{sK}$ and $\|K\|_2\le2$ bound the operator-norm remainder by $39^{241}/241!$. Downward rounding each approximate amplitude to the grid $2^{-100}$ adds at most one grid step. If the resulting amplitude error is $h$, the error per squared entry is at most $h(2+h)=\epsilon$.

With $q=17\epsilon\|B_0^{-1}\|_\infty$, rational arithmetic verifies $q<1$. For $w_0=B_0^{-1}\mathbf1/8$ the inverse perturbation bound yields

$$
\|B_s^{-1}\mathbf1/8-w_0\|_\infty\le\frac{q}{1-q}\|w_0\|_\infty <10^{-24}.
$$

The certified lower endpoint of every weight exceeds 0.027. Equality on the selected coordinates now implies equality on all 64 by injectivity. Column sums of the physical transition matrix give normalization. This implementation uses the physical site generator, rational ranks and a norm bound. It imports no part of the spectral checker. It certifies the same law because the site-coordinate solve is unique.

## References

- Baptista, Coutinho and Marques, [Unexpected Averages of Mixing Matrices](https://arxiv.org/abs/2308.16378).
- Godsil, [Average Mixing of Continuous Quantum Walks](https://arxiv.org/abs/1103.2578).
- Kang, [An Exact Obstruction to Uniform Average Mixing on the eleven-vertex path](https://arxiv.org/abs/2607.25490).
- Kang, [Arithmetic of Bohr Frequencies Governs Uniform Mixing in Randomly Timed Quantum Spin Chains](https://arxiv.org/abs/2609.14463).
- SCOPE-Science, [October 4 result](https://github.com/SCOPE-Science/SCOPE2026/blob/main/2026/10/04/uniform-average-mixing-on-the-eight-vertex-path-p-8--606431707242/RESULT.md) and [audit at an immutable commit](https://github.com/SCOPE-Science/SCOPE2026/commit/d3fc8998836a7ed5734ccb8a08323af1d6592fda).
