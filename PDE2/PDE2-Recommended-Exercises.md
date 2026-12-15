# PDE II · Recommended exercises

## A.7 · An unbounded function with finite energy

[Lecture notes, p. 8](PDE2-Reference-Notes.pdf#page=8) · Restatement of the example attributed there to Problem A.7 of reference [9].

**Problem.** On the disk $\Omega=\{x\in\mathbb R^2:|x|<1/2\}$, let

$$
u(x)=\log(-\log |x|),\qquad 0<|x|<1/2.
$$

Assign any finite value at zero. Show that $u\in H^1(\Omega)$ even though it has no continuous representative.

**Solution.** There are three things to check. The function must be square integrable, the candidate gradient must be square integrable, and that gradient must give the weak derivatives across the origin.

**1. The function.** In polar coordinates set $r=|x|$ and substitute $s=-\log r$. Since $r\,dr=-e^{-2s}\,ds$,

$$
\int_\Omega |u|^2\,dx
=2\pi\int_0^{1/2}(\log(-\log r))^2r\,dr
=2\pi\int_{\log 2}^\infty(\log s)^2 e^{-2s}\,ds<\infty.
$$

The lower endpoint is positive and the exponential controls the tail.

**2. The gradient.** Away from zero, the radial derivative is $1/(r\log r)$, so $g(x)=x/(|x|^2\log|x|)$ is the classical gradient. Its squared norm integrates to

$$
\int_\Omega |g|^2\,dx
=2\pi\int_0^{1/2}\frac{dr}{r(\log r)^2}
=2\pi\int_{\log 2}^\infty\frac{ds}{s^2}
=\frac{2\pi}{\log 2}.
$$

**3. The puncture.** Take $\psi\in C_c^\infty(\Omega)$ and integrate by parts on $D_\varepsilon=\Omega\setminus\overline{B_\varepsilon(0)}$. The outer boundary contributes zero. With $n$ the outward unit normal to the punctured disk,

$$
\int_{D_\varepsilon}u\,\partial_i\psi\,dx
=-\int_{D_\varepsilon}g_i\psi\,dx
+\int_{|x|=\varepsilon}u\psi n_i\,dS.
$$

The last term has absolute value at most $2\pi\varepsilon|\log(-\log\varepsilon)|\,\|\psi\|_\infty$, which tends to zero. The volume terms converge by integrability. This proves $\partial_i u=g_i$ weakly on the entire disk and hence $u\in H^1(\Omega)$.

**Conclusion.** For every $M>0$, the disk $0<|x|<\exp(-e^M)$ has positive area and $u>M$ there. Thus $u$ is essentially unbounded in every neighborhood of zero. Changing a null set cannot give a function continuous at zero.

## Reading list for the remaining exercises

The [lecture notes](PDE2-Reference-Notes.pdf) give the theory but omit the following problem statements. The table records the assigned numbers and related reading. Solutions for these numbers require the exercise pages.

| Assigned problems | Related reading in the notes |
| --- | --- |
| A.11, A.16 | Sobolev spaces, pp. 3–11 |
| 3.9, 3.10, 3.11 | Elliptic problems, pp. 12–19 |
| 5.3, 5.5, 5.6, 5.7 | Finite elements and error analysis, pp. 20–23 |
| 6.5, 6.7 | Eigenvalue problems, pp. 24–31 |
| 8.4, 8.5, 8.16 | Parabolic problems, pp. 32–40 |
| 10.3, 10.5 | Numerical methods for parabolic problems, pp. 40–44 |
| X.1, X.4 | Supplementary problem sheet needed |

Reference [9] in the notes is S. Larsson and V. Thomée, *Partial Differential Equations with Numerical Methods*. Exercise numbers and [theorem numbers](PDE2-Theorems-and-Proofs.md) are separate sequences.
