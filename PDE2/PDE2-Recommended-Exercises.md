# PDE II · Recommended exercises

**19 worked problems** · TMA026 / MMA430

Problems A.7–10.5 are restated from Per Ljung and Axel Målqvist, *Exercises and solutions* (8 May 2025). Page numbers below refer to that handout. X.1 and X.4 come from *Exercises in linear elasticity*. The solutions include corrections where a printed formula needs a qualification.

[Lecture notes](PDE2-Reference-Notes.pdf) · [Exam theorems and proofs](PDE2-Theorems-and-Proofs.md)

| Topic | Exercises | Source pages |
| --- | --- | --- |
| [Sobolev spaces](#sobolev-spaces) | A.7, A.11, A.16 | 3, 5, 7 |
| [Elliptic problems](#elliptic-problems) | 3.9, 3.10, 3.11 | 12–17 |
| [Finite elements](#finite-elements) | 5.3, 5.5, 5.6, 5.7 | 22–27 |
| [Eigenvalues and kernels](#eigenvalues-and-kernels) | 6.5, 6.7 | 35–36 |
| [Heat equation](#heat-equation) | 8.4, 8.5, 8.16 | 37–38, 42 |
| [Semidiscrete methods](#semidiscrete-methods) | 10.3, 10.5 | 46–48, 54 |
| [Linear elasticity](#linear-elasticity) | X.1, X.4 | Elasticity sheet, 1 |

**Notation.** Write $(\cdot,\cdot)$ and $\|\cdot\|$ for the real $L^2(\Omega)$ inner product and norm, $\|w\|_m$ for the $H^m$ norm, $|w|_1=\|\nabla w\|$ and $|w|_2=\|D^2w\|$ with the Frobenius norm. Constants $C$ are independent of mesh size. We use $\Gamma=\partial\Omega$.

## Sobolev spaces

### A.7 · An unbounded function of finite energy

**Problem.** On the disk $|x|<1/2$ in two dimensions, determine whether $v(x)=\log(-\log(|x|^2))$ belongs to $H^1$. Must every $H^1$ function be bounded and continuous?

**Solution.** Assign any value at the origin. Put $r=|x|$ and $s=-\log r$. Since $v=\log(2s)$, polar coordinates give

$$
\|v\|^2=2\pi\int_{\log 2}^\infty \log^2(2s)e^{-2s}\,ds<\infty.
$$

Away from zero, $v_r=1/(r\log r)$ and $g=\nabla v=x/(r^2\log r)$. Hence

$$
\|g\|^2=2\pi\int_0^{1/2}\frac{dr}{r\log^2 r}
=2\pi\int_{\log 2}^\infty s^{-2}\,ds=\frac{2\pi}{\log 2}.
$$

To verify the weak derivative, integrate $v\,\partial_i\psi$ by parts outside the disk of radius $\varepsilon$ for $\psi\in C_c^\infty(\Omega)$. The inner boundary term is bounded by $2\pi\varepsilon|\log(-2\log\varepsilon)|\,\|\psi\|_\infty\to0$. Both volume integrals converge, so $\int v\,\partial_i\psi=-\int g_i\psi$.

Thus $v\in H^1$. Since $v$ exceeds any prescribed bound on a sufficiently small punctured disk of positive area, it is essentially unbounded and has no continuous representative at zero.

### A.11 · A singular element of the dual space

**Problem.** On $(0,1)$ show that $f(x)=1/x$ is outside $L^2$ but defines an element of $H^{-1}$. Prove $|\langle f,v\rangle|\le C\|v'\|$ for $v\in H_0^1$ and deduce the failure of $H^{-1}\subset L^2$.

**Solution.** The integral $\int_\varepsilon^1 x^{-2}\,dx=1/\varepsilon-1$ diverges. In contrast, the absolutely continuous representative of a test function satisfies

$$
|v(x)|=\left|\int_0^x v'(s)\,ds\right|\le\sqrt{x}\,\|v'\|.
$$

Consequently $\int_0^1|v(x)|/x\,dx\le2\|v'\|$. The integral of $v/x$ is a bounded linear functional on $H_0^1$, hence belongs to its dual. If an $L^2$ function represented this functional, testing against compactly supported smooth functions would force it to equal $1/x$ almost everywhere. This contradicts the divergent integral.

### A.16 · A multiplicative trace estimate

**Problem.** For $v\in H^1((0,1)^2)$ prove

$$
\|v\|_{L^2(\Gamma)}^2
\le C\big(\|v\|^2+\|v\|\|\nabla v\|\big)
\le C'\|v\|\|v\|_1.
$$

The first norm must be squared, as in the handout's derivation. Scaling $v$ by a small constant disproves the unsquared version.

**Solution.** For smooth $v$, fix $y$ and use

$$
v(0,y)^2=v(x,y)^2-2\int_0^x v(s,y)v_x(s,y)\,ds.
$$

Bound the integral by the integral of the absolute value over the whole unit interval. Integrate in $x,y$ and use Cauchy–Schwarz. This bounds the left edge integral by $\|v\|^2+2\|v\|\|v_x\|$. Integrating from the opposite endpoint gives the same estimate for the right edge. Interchanging the coordinates gives the other two. Summing yields at most $4\|v\|^2+8\|v\|\|\nabla v\|$. Both factors $\|v\|$ and $\|\nabla v\|$ are bounded by $\|v\|_1$. Smooth approximation and continuity of the trace extend the estimate to $H^1$.

## Elliptic problems

### 3.9 · The Neumann compatibility condition

**Problem.** For $-\Delta u=f\in L^2(\Omega)$ with $\partial_nu=0$, prove that $\int_\Omega f=0$ is necessary. Explain the freedom to add constants. Formulate and prove unique solvability of the mean-zero problem on a bounded connected Lipschitz domain.

**Solution.** Integration by parts gives $(\nabla u,\nabla w)=(f,w)$ for $w\in H^1$. Setting $w=1$ gives the compatibility condition. Adding a constant leaves every derivative unchanged.

Assume compatibility. The space $V=\{w\in H^1:\int_\Omega w=0\}$ is closed since integration is continuous. Find $u\in V$ satisfying

$$
(\nabla u,\nabla w)=(f,w)\qquad(w\in V).
$$

The mean-zero Poincaré inequality makes $|w|_1$ an equivalent Hilbert norm on $V$. The left form is bounded and coercive with constant one in this norm, and $|(f,w)|\le C\|f\||w|_1$. Lax–Milgram gives a unique solution. For any $w\in H^1$, subtract its mean. Neither side changes, since $(f,1)=0$, so the full weak equation holds. The difference of any two unrestricted solutions has zero gradient by testing with that difference, hence is constant by connectedness.

### 3.10 · A corner singularity

**Problem.** On $0<r<1$, $0<\varphi<\omega=\pi/\beta$ with $\beta>0$, set $v=r^\beta\sin(\beta\varphi)$ and $u=(1-r^2)v$. Verify harmonicity of $v$, zero boundary values of $u$ and $-\Delta u=4(1+\beta)v\in H^1$. Investigate the claimed failures of $H^2$ for $\omega>\pi$ and $H^3$ for $\omega>\pi/2$.

**Solution.** The polar Laplacian gives

$$
\Delta(r^p\sin(\beta\varphi))=(p^2-\beta^2)r^{p-2}\sin(\beta\varphi).
$$

Apply this first with $p=\beta$ and then with $p=\beta+2$. The sine vanishes on the rays, and $1-r^2$ vanishes on the arc. Since $|\nabla v|^2=\beta^2r^{2\beta-2}$, its integral near zero is finite for $\beta>0$. This also proves the stated regularity of the forcing.

For $m=2,3$ the radial derivative along a fixed ray is

$$
\partial_r^m u=\big[(\beta)_m r^{\beta-m}-(\beta+2)_m r^{\beta+2-m}\big]\sin(\beta\varphi),
\quad (p)_m=p(p-1)\cdots(p-m+1).
$$

When $(\beta)_m\ne0$, on an angular interval where the sine is bounded away from zero, the first term dominates for small $r$. Its squared integral diverges if $2(\beta-m)+1\le-1$. A radial derivative along a ray is a bounded linear combination of Cartesian derivatives of the same order, so divergence precludes $H^m$.

Thus $\beta<1$ excludes $H^2$, and $0<\beta<2$ with $\beta\ne1$ excludes $H^3$. **Exception.** For $\omega=\pi$, $\beta=1$ and $u=(1-x^2-y^2)y$ is polynomial. The printed second claim needs this exception.

### 3.11 · Dirichlet regularity on a rectangle

**Problem.** For smooth $u$ vanishing on a rectangle's boundary, prove $|u|_2=\|\Delta u\|$ and derive $\|u\|_2\le C\|-\Delta u\|$.

**Solution.** Align the axes with the sides. Integrating first in $x$ and then in $y$ gives

$$
\int_\Omega u_{xx}u_{yy}=-\int_\Omega u_xu_{xyy}
=\int_\Omega u_{xy}^2.
$$

The first boundary term vanishes since $u_{yy}=0$ along vertical edges. The second vanishes since $u_x=0$ along horizontal edges. Both are tangential derivative identities for the zero boundary data. Expand the square to obtain

$$
\|\Delta u\|^2=\|u_{xx}\|^2+2\|u_{xy}\|^2+\|u_{yy}\|^2=|u|_2^2.
$$

Finally $|u|_1^2=-(u,\Delta u)\le\|u\||u|_2\le C_P |u|_1|u|_2$. Hence $|u|_1\le C_P|u|_2$ and $\|u\|\le C_P^2|u|_2$. Combining the three terms of the full norm proves the estimate.

## Finite elements

### 5.3 · The mass matrix

**Problem.** For a finite element basis $\{\Phi_i\}_{i=1}^{M_h}$ of $S_h$, turn $(P_hv-v,\chi)=0$ for every $\chi\in S_h$ into $BV=b$. Explain symmetry, positive definiteness and sparsity.

**Solution.** Write $P_hv=\sum_j V_j\Phi_j$ and test with $\Phi_i$. Then

$$
\sum_j(\Phi_j,\Phi_i)V_j=(v,\Phi_i),\qquad B_{ij}=(\Phi_j,\Phi_i),\quad b_i=(v,\Phi_i).
$$

Testing the basis suffices by linearity. Symmetry follows from the real inner product. For $z\ne0$, $z^TBz=\|\sum_j z_j\Phi_j\|^2>0$ by linear independence. Thus the system is uniquely solvable. With standard nodal bases two functions have zero product almost everywhere unless they share an element. On shape-regular triangular meshes of fixed degree each node has a bounded number of neighbors, giving $O(M_h)$ entries to store. Sparsity depends on local support and can disappear in a global basis.

### 5.5 · Local mesh sizes in the energy estimate

**Problem.** For conforming linear elements prove

$$
|u_h-u|_1\le C\left(\sum_K h_K^2|u|_{2,K}^2\right)^{1/2},
$$

where $h_K$ denotes the diameter of element $K$.

**Solution.** For the Poisson problem Galerkin orthogonality gives $|u-u_h|_1^2=(\nabla(u-u_h),\nabla(u-I_hu))$. Cancel after Cauchy–Schwarz to obtain $|u-u_h|_1\le |u-I_hu|_1$. For a general bounded coercive form use 5.6 with the equivalent gradient norm. The local linear interpolation estimate on a shape-regular mesh is $|u-I_hu|_{1,K}\le Ch_K|u|_{2,K}$. Square this before summing,

$$
|u-I_hu|_1^2=\sum_K |u-I_hu|_{1,K}^2\le C^2\sum_K h_K^2|u|_{2,K}^2.
$$

Taking square roots retains the local sizes even on a graded mesh.

### 5.6 · Best approximation with and without symmetry

**Problem.** On a Hilbert space $V$, suppose $|a(v,w)|\le C_1\|v\|_V\|w\|_V$, $a(v,v)\ge C_2\|v\|_V^2$ with $C_2>0$, and $|L(v)|\le C_3\|v\|_V$. Let $u$ solve $a(u,v)=L(v)$ on $V$ and $\tilde u$ solve the restricted problem in a finite-dimensional subspace $\tilde V$. Prove quasi-optimality with factor $C_1/C_2$. For symmetric $a$, prove exact best approximation in $\|v\|_a=\sqrt{a(v,v)}$ and improve the factor to $\sqrt{C_1/C_2}$.

**Solution.** Put $e=u-\tilde u$. Subtraction gives $a(e,w)=0$ for $w\in\tilde V$. Thus for any $\chi\in\tilde V$,

$$
C_2\|e\|_V^2\le a(e,e)=a(e,u-\chi)\le C_1\|e\|_V\|u-\chi\|_V.
$$

Cancel if $e\ne0$ and minimize over $\chi$. This step uses orthogonality in the second slot only.

If $a$ is symmetric it is an inner product. Expand $u-\chi=e+(\tilde u-\chi)$ to obtain

$$
\|u-\chi\|_a^2=\|e\|_a^2+\|\tilde u-\chi\|_a^2.
$$

The minimum occurs at $\chi=\tilde u$. Now $\sqrt{C_2}\|e\|_V\le\|e\|_a\le\|u-\chi\|_a\le\sqrt{C_1}\|u-\chi\|_V$, as claimed.

### 5.7 · Convection, diffusion and reaction

**Problem.** Formulate a finite element method for $-\nabla\cdot(a\nabla u)+b\cdot\nabla u+cu=f$ with zero Dirichlet data. Derive error bounds in $H^1$ and $L^2$.

**Solution.** Integrate the diffusion term by parts. With conforming continuous piecewise linear $V_h\subset H_0^1$, find $u_h\in V_h$ such that

$$
B(u_h,w_h)=(f,w_h),\qquad
B(z,w)=(a\nabla z,\nabla w)+(b\cdot\nabla z,w)+(cz,w)
$$

for every $w_h\in V_h$. Assume bounded coefficients, $a\ge a_0>0$ and $c-\frac12\nabla\cdot b\ge0$ with sufficiently regular $b$. Integrating the convection term against the same function yields $B(w,w)\ge a_0|w|_1^2$. Poincaré gives coercivity in $H^1$, and Cauchy–Schwarz gives boundedness. For $u\in H^2$, 5.6 and linear interpolation give

$$
\|e\|_1=\|u-u_h\|_1\le C\|u-I_hu\|_1\le Ch\|u\|_2.
$$

For the second bound solve the **adjoint** problem $B(w,z)=(w,e)$ for every $w\in H_0^1$. Assume $\|z\|_2\le C\|e\|$. Orthogonality gives

$$
\|e\|^2=B(e,z-I_hz)\le Ch\|e\|_1\|z\|_2\le Ch\|e\|_1\|e\|.
$$

Hence $\|e\|\le Ch^2\|u\|_2$. If the primal problem also has $H^2$ regularity, replace $\|u\|_2$ in both bounds by $C\|f\|$. The slot occupied by $z$ matters because of convection.

## Eigenvalues and kernels

### 6.5 · Largest finite difference eigenvalue

**Problem.** On $[0,1]$ let $h=1/M$, $U_0=U_M=0$ and $D^+U_j=(U_{j+1}-U_j)/h$. For the centered operator

$$
(A_hU)_j=-\frac{a_{j+1/2}D^+U_j-a_{j-1/2}D^+U_{j-1}}{h}+c_jU_j,
\quad 1\le j<M,
$$

show that the largest eigenvalue satisfies $\Lambda_{M-1}\le CM^2$ for uniformly bounded coefficients.

**Solution.** In the mesh inner product $(U,V)_h=h\sum_{j=1}^{M-1}U_jV_j$, shift the second flux sum one index. The endpoint terms vanish, leaving the symmetric form

$$
(A_hU,V)_h=h\sum_{j=0}^{M-1}a_{j+1/2}D^+U_jD^+V_j+
h\sum_{j=1}^{M-1}c_jU_jV_j.
$$

Since $\sum_j(U_{j+1}-U_j)^2\le4\sum_{j=1}^{M-1}U_j^2$, every Rayleigh quotient is at most $4\|a\|_\infty h^{-2}+\|c\|_\infty$. Maximize and use $h^{-2}=M^2\ge1$.

### 6.7 · Green's function for Poisson's equation

**Problem.** Given a real orthonormal Dirichlet eigenbasis $-\Delta\phi_j=\lambda_j\phi_j$, derive the Green kernel for the homogeneous Dirichlet Poisson problem.

**Solution.** Let $u$ solve $-\Delta u=f$. Testing with $\phi_j$ and using symmetry gives $\lambda_j(u,\phi_j)=(f,\phi_j)$. Thus the first $N$ modes of $u$ are

$$
u_N(x)=\sum_{j=1}^N\frac{(f,\phi_j)}{\lambda_j}\phi_j(x)
=\int_\Omega\left(\sum_{j=1}^N\frac{\phi_j(x)\phi_j(y)}{\lambda_j}\right)f(y)\,dy.
$$

By Parseval the tail has norm at most $\lambda_{N+1}^{-1}\|f\|$. The limiting inverse operator therefore has kernel

$$
G(x,y)=\sum_{j=1}^\infty\frac{\phi_j(x)\phi_j(y)}{\lambda_j}.
$$

Both factors have the same index. The series is understood through its action on data, or distributionally. Applying $-\Delta_x$ cancels $\lambda_j^{-1}$ and gives the identity kernel by completeness. This argument requires no pointwise convergence on the diagonal.

## Heat equation

Use homogeneous Dirichlet conditions and the eigenpairs from 6.7, ordered by increasing eigenvalue.

### 8.4 · Semigroup, decay and smoothing

**Problem.** For $E(t)v=\sum_i e^{-\lambda_i t}(v,\phi_i)\phi_i$, show $E(0)=I$, $E(s+t)=E(s)E(t)$ and $\|E(t)v\|\le e^{-\lambda_1t}\|v\|$. For nonnegative integers $j,k$ and $t>0$ prove

$$
\|\Delta^k\partial_t^j E(t)v\|\le C_{j,k}t^{-(j+k)}e^{-\lambda_1t/2}\|v\|.
$$

**Solution.** Completeness gives the identity at zero. Each application of $E(t)$ multiplies coefficient $i$ by $e^{-\lambda_i t}$, so composition multiplies it by $e^{-\lambda_i(s+t)}$. Parseval gives $\|E(t)v\|^2=\sum_i e^{-2\lambda_i t}|(v,\phi_i)|^2\le e^{-2\lambda_1t}\|v\|^2$.

Put $m=j+k$. On finite sums the absolute differentiated multiplier is

$$
\lambda_i^m e^{-\lambda_i t}
=t^{-m}(\lambda_i t)^m e^{-\lambda_i t/2} e^{-\lambda_i t/2}
\le t^{-m}\sup_{x\ge0}(x^me^{-x/2})\,e^{-\lambda_1t/2}.
$$

Apply Parseval again. The same bound on tails gives convergence uniformly on positive time intervals bounded away from zero, justifying passage to the differentiated series.

### 8.5 · Time-weighted energy

**Problem.** For $u_t-\Delta u=f$, $u(0)=v$, prove for $0<t\le T$ that

$$
\int_0^t s\|u_t(s)\|^2\,ds\le C(T)F(t),\qquad
|u(t)|_1^2\le C(T)t^{-1}F(t),\qquad
F(t)=\|v\|^2+\int_0^t\|f(s)\|^2\,ds.
$$

**Solution.** Test the weak equation with $u$. Using Poincaré and Young gives $(d/ds)\|u\|^2+|u|_1^2\le C_P^2\|f\|^2$. Integrate to bound $\int_0^t|u|_1^2\,ds\le C F(t)$.

Next test with $su_t$. Since $2s(f,u_t)\le s\|f\|^2+s\|u_t\|^2$, the product rule yields

$$
s\|u_t\|^2+\frac{d}{ds}(s|u|_1^2)\le s\|f\|^2+|u|_1^2.
$$

Integration gives $\int_0^t s\|u_t\|^2\,ds+t|u(t)|_1^2\le (T+C)F(t)$. Both terms are nonnegative, giving the two claims. For merely $L^2$ initial data first perform the argument on finite eigenfunction expansions with projected data. The initial weighted term is zero there. The bounds are independent of dimension and pass to the limit by summing the nonnegative modal energies.

### 8.16 · The heat kernel

**Problem.** Express the solution of $u_t-\Delta u=0$ with $u(0)=v$ as $\int_\Omega G(x,y,t)v(y)\,dy$. Find $G$ in terms of normalized Dirichlet eigenfunctions.

**Solution.** Testing against $\phi_j$ yields $u_j'+\lambda_j u_j=0$ with $u_j(0)=(v,\phi_j)$. Thus $u_j(t)=e^{-\lambda_jt}(v,\phi_j)$. Expand the inner product in each finite sum to obtain

$$
u_N(x,t)=\int_\Omega G_N(x,y,t)v(y)\,dy,\quad
G_N(x,y,t)=\sum_{j=1}^N e^{-\lambda_jt}\phi_j(x)\phi_j(y).
$$

For $t>0$ the omitted part has $L^2$ norm at most $e^{-\lambda_{N+1}t}\|v\|$. Passing to the limit proves the representation with

$$
G(x,y,t)=\sum_{j=1}^\infty e^{-\lambda_jt}\phi_j(x)\phi_j(y).
$$

At zero the operator tends to the identity in $L^2$ by dominated convergence of the modal squared errors. Each multiplier integrates over positive time to $1/\lambda_j$, recovering the Poisson kernel of 6.7 mode by mode.

## Semidiscrete methods

### 10.3 · Spectrum of the discrete Laplacian

**Problem.** On a conforming space $S_h\subset H_0^1$ of dimension $M_h$, define $A_h=-\Delta_h$ by $(A_h\psi,\chi)=(\nabla\psi,\nabla\chi)$. (a) Prove self-adjointness and positive definiteness. (b) Derive the eigenfunction expansion and identify $\|\Delta_h\|$ in the $L^2$ operator norm. (c) Use $|\chi|_1\le Ch^{-1}\|\chi\|$ to bound that norm.

**Solution.** **(a)** The form is symmetric, so $(A_h\psi,\chi)=(\psi,A_h\chi)$. Also $(A_h\psi,\psi)=|\psi|_1^2$, which vanishes only at zero by Poincaré.

**(b)** The finite-dimensional spectral theorem gives an orthonormal basis $\phi_{i,h}$ with $0<\lambda_{1,h}\le\cdots\le\lambda_{M_h,h}$. Expanding $v_h$ in this basis gives

$$
A_hv_h=\sum_{i=1}^{M_h}\lambda_{i,h}(v_h,\phi_{i,h})\phi_{i,h},\qquad
\|A_hv_h\|^2\le\lambda_{M_h,h}^2\|v_h\|^2.
$$

Equality holds on the last eigenvector, hence $\|\Delta_h\|=\|A_h\|=\lambda_{M_h,h}$.

**(c)** The largest Rayleigh quotient is $\max_{\chi\ne0}|\chi|_1^2/\|\chi\|^2$. Squaring the inverse inequality bounds this by $C^2h^{-2}$.

### 10.5 · A logarithmic error bound

**Problem.** For the semidiscrete heat equation assume $\|\Delta_h\|\le Ch^{-2}$ and $\|v_h-v\|\le Ch^2\|v\|_2$. With $M(t)=\max_{0\le s\le t}\|u(s)\|_2$, show

$$
\|u_h(t)-u(t)\|\le Ch^2\big(1+\log(t/h^2)\big)M(t)
\qquad(t\ge h^2).
$$

For all $t>0$ use $\log^+ x=\max(0,\log x)$ in place of $\log x$. The printed factor becomes negative for $t<h^2/e$.

**Solution.** Let $P_h$ be the orthogonal volume projection, $R_h$ the Ritz projection defined by $(\nabla R_hw,\nabla\chi)=(\nabla w,\nabla\chi)$ for $\chi\in S_h$, and $E_h(r)=e^{-rA_h}$. Use the usual linear element estimate $\|(R_h-I)w\|\le Ch^2\|w\|_2$ under elliptic regularity.

**1. Split the error.** Put $\rho=R_hu-u$ and $\theta=u_h-R_hu$. Then $\|\rho(s)\|\le Ch^2M(t)$ for $s\le t$. Subtract the equations and use Ritz orthogonality to obtain $\theta'+A_h\theta=-P_h\rho'$. Variation of constants gives

$$
\theta(t)=E_h(t)\theta(0)-\int_0^t E_h(t-s)P_h\rho'(s)\,ds.
$$

**2. Move the derivative.** Integrate by parts in $s$, initially for smooth data. Since $\theta(0)+P_h\rho(0)=P_h(v_h-v)$,

$$
\theta(t)=E_h(t)P_h(v_h-v)-P_h\rho(t)
+\int_0^t A_hE_h(t-s)P_h\rho(s)\,ds.
$$

Both $P_h$ and $E_h$ are contractions, so the first two terms together cost at most $Ch^2M(t)$. The new formula involves no time derivative of $u$.

**3. Estimate the integral.** By 10.3 and $\sup_{\lambda\ge0}\lambda e^{-r\lambda}=1/(er)$,

$$
\|A_hE_h(r)\|\le C\min(h^{-2},r^{-1}).
$$

With $r=t-s$ the integral is bounded by $Ch^2M(t)$ times

$$
\int_0^t\min(h^{-2},r^{-1})\,dr=
\begin{cases}
t/h^2,&0<t\le h^2,\\
1+\log(t/h^2),&t>h^2.
\end{cases}
$$

Finally add $\|\rho(t)\|$. The short-time integral is at most one, proving the positive-part version as well.

## Linear elasticity

### X.1 · Stress in equilibrium

**Problem.** Construct a nonzero stress tensor on a planar domain in equilibrium with zero body force.

**Solution.** Static balance requires $-\operatorname{div}\sigma=0$, with divergence taken row by row. Choose the symmetric, spatially varying stress

$$
\sigma(x_1,x_2)=\begin{pmatrix}1+x_2^2&0\\0&1+x_1^2\end{pmatrix}.
$$

The first component of its divergence is $\partial_1(1+x_2^2)+\partial_2 0=0$ and the second is $\partial_1 0+\partial_2(1+x_1^2)=0$. Both diagonal entries are positive. The corresponding boundary traction is $\sigma n$. Zero body force alone imposes no zero-traction condition.

### X.4 · Trace of the strain tensor

**Problem.** Show $\varepsilon(v):I=\nabla\cdot v$, where $\varepsilon(v)=(\nabla v+\nabla v^T)/2$ and the colon denotes the Frobenius product.

**Solution.** The entries of the identity are $\delta_{ij}$, so contraction with $I$ keeps only the diagonal. Therefore

$$
\varepsilon(v):I=\sum_{i,j}\tfrac12(\partial_jv_i+\partial_iv_j)\delta_{ij}
=\sum_i\tfrac12(\partial_iv_i+\partial_iv_i)
=\sum_i\partial_iv_i=\nabla\cdot v.
$$

In two dimensions this is $\partial_1v_1+\partial_2v_2$. The same calculation holds in any dimension, including for weak derivatives of $H^1$ vector fields.
