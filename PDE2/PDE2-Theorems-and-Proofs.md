# PDE II · Ten exam theorems and their proofs

The numbers follow the exam list. Page references and local theorem numbers refer to Axel Målqvist's [Lecture notes, 2024/25](PDE2-Reference-Notes.pdf). The notes combine 5.3 and 5.4 in one theorem. Here the energy estimate and the duality estimate are separated.

**Notation.** On a bounded domain $\Omega$, write $(\cdot,\cdot)$ and $\|\cdot\|$ for the real $L^2(\Omega)$ inner product and norm. Put $V=H_0^1(\Omega)$, $|w|_1=\|\nabla w\|$ and $\|w\|_k=\|w\|_{H^k(\Omega)}$. Poincaré gives $\|w\|\le C_P|w|_1$ on $V$. Constants denoted by $C$ may change between estimates and are independent of mesh size.

## A.4 · The trace inequality

*Theorem 11, pp. 9–10*

**Statement.** If $\Omega\subset\mathbb R^d$ has smooth or polygonal Lipschitz boundary $\Gamma$, restriction to the boundary on $C^1(\overline\Omega)$ extends uniquely to a bounded linear map

$$
\gamma:H^1(\Omega)\longrightarrow L^2(\Gamma),\qquad
\|\gamma w\|_{L^2(\Gamma)}\le C\|w\|_1.
$$

**Proof.** First take a smooth function. In a flat strip of height $a$, fix the tangential coordinate $y$ and put $g(s)=w(y,s)$. For $0<s<a$ the fundamental theorem of calculus and Cauchy–Schwarz give

$$
|g(0)|^2=\left|g(s)-\int_0^s g'(r)\,dr\right|^2
\le 2|g(s)|^2+2a\int_0^a|g'(r)|^2\,dr.
$$

Average in $s$ and integrate in $y$. The boundary integral is bounded by $2/a$ times the squared volume norm of $w$ plus $2a$ times that of its normal derivative.

Locally the boundary is a Lipschitz graph $x_d=b(y)$. On a smaller patch use $g(s)=w(y,b(y)+s)$, orienting the last axis inward. The volume Jacobian is one and the boundary factor $\sqrt{1+|\nabla b|^2}$ is bounded. A finite cover gives the claimed inequality on the whole boundary.

For $w\in H^1$, choose smooth $w_j\to w$ in $H^1$ by density. The estimate on $w_j-w_k$ makes the restrictions Cauchy in $L^2(\Gamma)$. Define the trace by their limit. Applying the same estimate to two approximating sequences proves independence of the sequence. Passing to the limit proves boundedness, and density gives uniqueness. $\square$

## 3.6 · Well-posedness of the elliptic Dirichlet problem

*Theorem 19, pp. 15–16*

**Statement.** For $f\in L^2$, bounded coefficients $0<a_0\le a\le a_1$, $|b|\le b_1$, $c\le c_1$ and $c-\frac12\operatorname{div} b\ge0$, assume $b$ sufficiently regular for integration by parts. There is a unique $u\in V$ such that

$$
B(u,w):=(a\nabla u,\nabla w)+(b\cdot\nabla u,w)+(cu,w)=(f,w)
\quad(w\in V),\qquad \|u\|_1\le C\|f\|.
$$

**Proof.** Equip $V$ with the equivalent norm $|\cdot|_1$. Cauchy–Schwarz and Poincaré give

$$
|B(z,w)|\le (a_1+b_1C_P+\|c\|_\infty C_P^2)|z|_1|w|_1,
\qquad |(f,w)|\le C_P\|f\||w|_1.
$$

Since the trace of $w$ vanishes, integrating $b\cdot\nabla(w^2)/2$ by parts gives

$$
B(w,w)=\int_\Omega a|\nabla w|^2+
\left(c-\tfrac12\operatorname{div}b\right)w^2\,dx
\ge a_0|w|_1^2.
$$

The identity extends from smooth compactly supported functions by density. Lax–Milgram now gives existence and uniqueness. Taking $w=u$ yields $a_0|u|_1^2\le C_P\|f\||u|_1$. Cancel for nonzero $u$ and use norm equivalence. The zero case is immediate. $\square$

## 5.3 · Galerkin quasi-optimality and first-order convergence

*Theorem 23, p. 22*

**Statement.** Let $B$ be bounded and coercive on $V$ with constants $M,\alpha$ in the $H^1$ norm. Let $u$ solve the weak problem and $u_h$ its conforming Galerkin approximation in $V_h\subset V$. Then

$$
\|u-u_h\|_1\le (M/\alpha)\min_{\chi\in V_h}\|u-\chi\|_1.
$$

For continuous piecewise linear elements on a shape-regular mesh with the usual interpolation estimate and $u\in H^2$, this gives $\|u-u_h\|_1\le Ch\|u\|_2$.

**Proof.** Set $e=u-u_h$. Subtract the equations with a common test function to get $B(e,w_h)=0$ for every $w_h\in V_h$. For any $\chi\in V_h$,

$$
\alpha\|e\|_1^2\le B(e,e)=B(e,u-\chi)+B(e,\chi-u_h)
=B(e,u-\chi)\le M\|e\|_1\|u-\chi\|_1.
$$

If $e\ne0$, divide and minimize. For the rate take $\chi=I_hu$ and use $\|u-I_hu\|_1\le Ch\|u\|_2$. The proof uses no symmetry. $\square$

## 5.4 · Second-order convergence in the volume norm

*Theorem 23, pp. 22–23*

**Statement.** In 5.3 take $B(z,w)=(\nabla z,\nabla w)$ and assume Dirichlet regularity for Poisson's equation, meaning that the weak solution of $-\Delta z=g$ belongs to $H^2$ and $\|z\|_2\le C\|g\|$. Then

$$
\|u-u_h\|\le Ch^2\|u\|_2\le Ch^2\|f\|.
$$

**Proof.** Solve $-\Delta z=e=u-u_h$ with zero boundary data. Testing this auxiliary equation with $e$, using symmetry and then Galerkin orthogonality, gives

$$
\|e\|^2=B(e,z-I_hz)\le |e|_1\,Ch\|z\|_2\le Ch|e|_1\|e\|.
$$

Cancel one factor of $\|e\|$ unless it is zero. Apply 5.3 to $u$ and regularity to the original equation. The extra power of $h$ comes from approximating the auxiliary solution. $\square$

## 6.5 · Min–max characterization

*Theorem 31, p. 28*

**Statement.** Let $A=-\Delta$ with homogeneous Dirichlet conditions. Order its eigenvalues with multiplicity as $\lambda_1\le\lambda_2\le\cdots$ and choose $L^2$-orthonormal eigenfunctions $\phi_j$. With $R(w)=|w|_1^2/\|w\|^2$,

$$
\lambda_n=\min_{\substack{S\subset V\\ \dim S=n}}\ \max_{0\ne w\in S}R(w).
$$

**Proof.** In $E_n=\operatorname{span}\{\phi_1,\ldots,\phi_n\}$, the quotient of $\sum c_j\phi_j$ equals $\sum\lambda_j c_j^2/\sum c_j^2$. Its maximum is $\lambda_n$, attained at $\phi_n$.

For any other $n$-dimensional $S$, the $n-1$ homogeneous equations $(w,\phi_j)=0$ for $j<n$ have a nonzero solution in $S$. By the variational definition of the $n$th eigenvalue as the minimum on $E_{n-1}^{\perp}\cap V$, this vector satisfies $R(w)\ge\lambda_n$. Hence no subspace has a smaller maximum. $\square$

## 6.7 · Conforming eigenvalue bounds

*Theorem 34, pp. 30–31*

**Statement.** On a convex domain with the regularity of 5.4, use the conforming linear elements of 5.3. For each fixed $n$, the $n$th discrete Dirichlet eigenvalue satisfies

$$
\lambda_n\le\Lambda_n\le\lambda_n+C_n h^2\qquad(0<h\le h_0(n)).
$$

**Proof.** The discrete min–max formula restricts the trial spaces in 6.5 to subspaces of $V_h$, proving the lower bound. For the upper bound define the Ritz projection by $(\nabla R_hw,\nabla\chi)=(\nabla w,\nabla\chi)$ for $\chi\in V_h$. Orthogonality gives $|R_hw|_1\le |w|_1$. For $w\in E_n$,

$$
\|Aw\|^2=\sum_{j=1}^n\lambda_j^2|(w,\phi_j)|^2\le\lambda_n^2\|w\|^2.
$$

Apply 5.4 with data $Aw$. Thus $\|w-R_hw\|\le Ch^2\lambda_n\|w\|$. Put $\delta=Ch^2\lambda_n\le1/2$. Then $\|R_hw\|\ge(1-\delta)\|w\|$, so the projection is injective on $E_n$ and its image has dimension $n$. Testing the discrete minimum on this image gives

$$
\Lambda_n\le\max_{0\ne w\in E_n}R(R_hw)
\le\frac{\lambda_n}{(1-\delta)^2}
\le\lambda_n+8\lambda_n\delta.
$$

This proves the estimate for fixed $n$. $\square$

## 8.3 · Heat equation by eigenfunction expansion

*Theorem 36, pp. 33–34*

**Statement.** On a bounded smooth domain, for $v\in L^2$ and the eigenpairs of 6.5,

$$
u(t)=\sum_{j=1}^\infty e^{-\lambda_j t}(v,\phi_j)\phi_j
$$

is smooth for $t>0$, solves $u_t-\Delta u=0$ classically with zero boundary values, and converges to $v$ in $L^2$ as $t\downarrow0$.

**Proof.** Write $v_j=(v,\phi_j)$. Parseval gives $\sum |v_j|^2=\|v\|^2$. The squared initial error is $\sum |e^{-\lambda_j t}-1|^2|v_j|^2$. Each term tends to zero and is bounded by $|v_j|^2$, so dominated convergence proves the initial condition.

For nonnegative integers $k,m$ and $t\ge\tau>0$, the squared norm of any finite tail after applying $A^k\partial_t^m$ is

$$
\sum_{j=N}^M\lambda_j^{2(k+m)}e^{-2\lambda_j t}|v_j|^2
\le C_{k,m}\tau^{-2(k+m)}\sum_{j=N}^M|v_j|^2.
$$

Indeed $s^{k+m}e^{-s}$ is bounded. Hence every time derivative converges uniformly on compact positive time intervals in each graph norm of $A^k$. Termwise differentiation is justified and gives $u_t=-Au$. Repeated elliptic regularity on the smooth domain gives spatial $H^{2k}$ regularity for every $k$, also for the time derivatives. Taking $2k>r+d/2$ and using Sobolev embedding gives continuous spatial derivatives through order $r$. The zero trace passes to the limit in $H^1$ and thus holds pointwise for positive time. $\square$

## 8.5 · Two energy estimates for the forced heat equation

*Theorem 40, pp. 37–38*

**Statement.** Suppose $u(0)=v$ and $(u_t,w)+(\nabla u,\nabla w)=(f,w)$ for all $w\in V$. For $f\in L^2(0,T;L^2)$ and a sufficiently regular solution,

$$
\|u(t)\|^2+\int_0^t |u(s)|_1^2\,ds
\le\|v\|^2+C_P^2\int_0^t\|f(s)\|^2\,ds.
$$

For $v\in V$ and sufficient regularity to test with $u_t$, one also has

$$
|u(t)|_1^2+\int_0^t\|u_t(s)\|^2\,ds
\le |v|_1^2+\int_0^t\|f(s)\|^2\,ds.
$$

**Proof.** First test with $u$. Poincaré and Young's inequality give

$$
\tfrac12\frac{d}{dt}\|u\|^2+|u|_1^2
=(f,u)\le C_P\|f\||u|_1
\le\tfrac12 C_P^2\|f\|^2+\tfrac12|u|_1^2.
$$

Move the last term to the left, multiply by two and integrate from zero to $t$. For the second estimate take $w=u_t$. Now the gradient term is the time derivative of the energy,

$$
\|u_t\|^2+\tfrac12\frac{d}{dt}|u|_1^2
=(f,u_t)\le\tfrac12\|f\|^2+\tfrac12\|u_t\|^2.
$$

Absorb half of $\|u_t\|^2$, double and integrate. The initial gradient term explains why the second estimate requires $v\in V$. $\square$

## 8.6 · Parabolic maximum principle

*Theorem 38, p. 36*

**Statement.** Let $u$ be continuous on $\overline\Omega\times[0,T]$ and $C^{2,1}$ in $\Omega\times(0,T]$. If $u_t-\Delta u\le0$, then

$$
\max_{\overline\Omega\times[0,T]}u=\max_{\Gamma_p}u,\qquad
\Gamma_p=(\overline\Omega\times\{0\})\cup(\partial\Omega\times[0,T]).
$$

**Proof.** For $\varepsilon>0$ put $w=u-\varepsilon t$. Then $w_t-\Delta w\le-\varepsilon$. By compactness $w$ attains a maximum. If it lies outside $\Gamma_p$, its spatial coordinate is interior, so $\Delta w\le0$. At an interior time $w_t=0$. At $T$ the left derivative is nonnegative because $w(x,T)-w(x,T-s)\ge0$ for small $s>0$. Either way $w_t-\Delta w\ge0$, a contradiction.

Thus $u(x,t)\le\max_{\Gamma_p} w+\varepsilon T\le\max_{\Gamma_p}u+\varepsilon T$. Let $\varepsilon\downarrow0$. The reverse inequality follows by inclusion. $\square$

## 10.1 · Semidiscrete heat equation error

*Theorem 42, pp. 40–42*

**Statement.** In the convex two-dimensional setting of the notes, assume the Ritz estimate of 5.4. Let $u$ solve the problem in 8.5 and let $u_h(t)\in V_h$ satisfy the same weak equation for every test function in $V_h$, with $u_h(0)=v_h$. Assume $v\in H^2\cap V$ and $u_t\in L^1(0,T;H^2\cap V)$. Then

$$
\|u(t)-u_h(t)\|\le\|v_h-v\|
+Ch^2\left(\|v\|_2+\int_0^t\|u_t(s)\|_2\,ds\right).
$$

**Proof.** Split $u_h-u=\theta+\rho$, where $\theta=u_h-R_hu$ and $\rho=R_hu-u$. The fixed Ritz projection commutes with time differentiation. By 5.4,

$$
\|\rho(t)\|\le Ch^2\|u(t)\|_2,\qquad
\|\rho_t(t)\|\le Ch^2\|u_t(t)\|_2.
$$

Subtract the weak equations. Since $(\nabla\rho,\nabla\chi)=0$ for $\chi\in V_h$, the discrete error satisfies

$$
(\theta_t,\chi)+(\nabla\theta,\nabla\chi)=-(\rho_t,\chi).
$$

Choose $\chi=\theta$ and drop the nonnegative gradient term. Then $\frac12(d/dt)\|\theta\|^2\le\|\rho_t\|\|\theta\|$. To include times when $\theta=0$, divide by $\sqrt{\|\theta\|^2+\varepsilon^2}$ and integrate the resulting derivative of this square root. Letting $\varepsilon\downarrow0$ gives

$$
\|\theta(t)\|\le\|\theta(0)\|+\int_0^t\|\rho_t(s)\|\,ds.
$$

Finally $\|\theta(0)\|\le\|v_h-v\|+Ch^2\|v\|_2$ and $\|u(t)\|_2\le\|v\|_2+\int_0^t\|u_t(s)\|_2\,ds$. Add the bound for $\rho(t)$ and collect terms. $\square$
