# A strong convexity certificate for Thomson minima

Let $M(n)$ count connected components of Coulomb local minima on the unit sphere up to orthogonal transformations and permutations. I obtain the following rigorous lower bounds.

| $n$ | 65 | 66 | 67 | 81 | 82 | 83 |
|---|---:|---:|---:|---:|---:|---:|
| Lower bound | 3 | 2 | 1 | 8 | 11 | 15 |

The 40 certificates also give the same lower bounds for every common radial pair potential $1/d+\psi(d)$ for which $\psi$ is twice continuously differentiable on $(0,2]$ and

$$
 \sup_{[1/3,2]} |\psi'|\le 10^{-15},\qquad
 \sup_{[1/3,2]} |\psi''|\le 10^{-6}.
$$

These small perturbations quantify a sufficient margin for the proof. No robustness on physically significant scales is asserted. Even the bound of one at size 67 is only included to give a strict local witness. The computation does not establish completeness, exponential growth, or a new lowest energy.

## Slice and deterministic test

Take a labeled center with unit vectors $p_i$, with $p_1$ north and $p_2$ in the open positive-$x$ half of the $xz$ plane. Choose orthonormal tangent frames $U_i$, using zero columns for particle 1 and just the meridian tangent $(p_{2z},0,-p_{2x})$ for particle 2. Write

$$
 x_i(y)=p_i\sqrt{1-|y_i|^2}+U_i y_i,
 \qquad y\in\mathbb R^{2n-3}.
$$

Require that $p_{2x}>10^{-8}$, and work on the closed Euclidean ball $|y|\le\rho=10^{-9}$. Every configuration there is in a smooth slice for rotations. Indeed the first two vectors define a frame by Gram–Schmidt and a cross product, and the second retains positive $x$ in the chart. Fixing the frame removes exactly three coordinates. The other coordinates are recovered by orthogonal projections on the chosen tangent frames.

For $3\le n\le83$, the following three inequalities for the unperturbed energy $E$ at zero suffice to place a unique critical point of the perturbed energy inside this ball, with strictly positive Hessian.

1. Every squared pair distance exceeds $0.1225$.
2. $\|\nabla E(0)\|_2<10^{-12}$.
3. $H=\nabla^2 E(0)\succ0.004 I$.

To prove the test, restrict to any line of unit speed in chart coordinates with direction $v$. Let $w_{ij}=|v_i|+|v_j|$. At all points in the ball, the first, second and third directional derivatives of $R=x_i-x_j$ have norms at most $1.01w_{ij}$, $1.01w_{ij}^2$ and $1.01w_{ij}^3$, respectively. Indeed for $a=\sqrt{1-|y_i|^2}$ the three scalar derivatives are
$$
 -b/a,\quad -c/a-b^2/a^3,\quad -3bc/a^3-3b^3/a^5,
 \qquad b=y_i\cdot v_i,\quad c=|v_i|^2.
$$
Use $|b|\le\rho |v_i|$ and $a\ge\sqrt{1-\rho^2}$. Each chord remains longer than $1/3$ by the first derivative bound. The third derivative of $1/d$ for $d=|R|$ is bounded in absolute value by
$$
 24 d^{-4}|R'|^3+12d^{-3}|R'||R''|+d^{-2}|R'''|
 \le 2400w_{ij}^3.
$$
This follows by differentiating $(R\cdot R)^{-1/2}$ three times. Since $\sum_{i<j} w_{ij}^3\le4(n-1)\sum_i|v_i|^3\le4(n-1)$, the third derivative along any unit line is bounded by $9600(n-1)$. The same bound holds on a mixed triple of unit directions by the symmetric multilinear norm identity on a real Hilbert space. A direct proof for triples follows below. Hence the Hessian changes in operator norm by at most $9600\cdot82\rho<0.000788$.

For the pair perturbation use $|d'|\le |R'|$, $|d''|\le |R''|+|R'|^2/d$. Also $\sum w_{ij}^2\le2(n-1)$, so by Cauchy–Schwarz $\sum w_{ij}\le\sqrt{\binom n2 2(n-1)}$. The perturbation gradient has norm below $0.76\times10^{-12}$, and its Hessian has norm at most

$$
 164\left[1.01^2\cdot10^{-6}+(1.01+3\cdot1.01^2)\cdot10^{-15}\right]<0.000168.
$$

Thus the total Hessian exceeds $0.003 I$. At the boundary its outward radial derivative is at least $0.003\rho-1.76\times10^{-12}>0$. A minimum on the compact ball exists, lies inside, and is unique by strict convexity. The only critical point there is this minimum. The rotation slice makes it a strict isolated local minimum modulo rotations. A further finite quotient by reflections and permutations preserves isolation, as the union of finitely many translated isolating neighborhoods is an invariant neighborhood.

### Norm identity for triples

For a real symmetric trilinear form $T$ in finite dimension let $M$ be its maximal absolute value on unit triples. If $M>0$, some maximizing triple is $(u,u,v)$ by the spectral theorem applied with the last argument fixed. Among these take one maximizing $|u\cdot v|$, and adjust signs so that $u\cdot v=c\ge0$ and $T(u,u,v)=M$ (flipping both first arguments leaves the value unchanged). In the symmetric matrix $A$ of $T(u,\cdot,\cdot)$, equality implies $Au=Mv$ and $Av=Mu$. If $c<1$, the unit vector $w=(u+v)/|u+v|$ satisfies $Aw=Mw$. Then $(w,w,u)$ also maximizes and $w\cdot u=\sqrt{(1+c)/2}>c$, a contradiction. Hence the norm is attained on the diagonal.

## Checking the certificates

Each triple of signed integers in centers.json is normalized to a point using Arb. The first vector is on the positive $z$ axis. For $i\ge3$, use the normalized cross product of $p_i$ with the coordinate axis of least absolute component, and complete the frame by crossing with $p_i$. At zero the contributions of a pair to the gradient and Hessian are

$$
 -J^\top R/d^3,\qquad
 J^\top(3RR^\top/d^5-I/d^3)J+I_{ij}/(2d).
$$

Here $R=p_i-p_j$, $J$ has the two blocks $U_i,-U_j$ and zeros elsewhere, and $I_{ij}$ is the identity on those two slots and zero elsewhere. The final term follows from the second derivative of the chart and $p_i\cdot R=-p_j\cdot R=d^2/2$.

The program forms the matrix $H-0.004I$ in ball arithmetic. A floating-point inverse Cholesky factor proposes a matrix $C$. All entries of the congruence $C(H-0.004I)C^\top$ are then enclosed with Arb. A positive lower bound for each diagonal entry minus the sum of absolute off-diagonal entries in its row proves positivity. This also forces $C$ to have full rank. No error estimate for the numerical Cholesky routine is needed.

For Coulomb energy, convexity places the minimum between $E(0)-10^{-21}$ and $E(0)$, using the center gradient and radius. The checker requires successive such intervals at fixed size to be separated by more than $0.0005$. Under any stated perturbation the new minima remain inequivalent because even the *unperturbed* energy changes on each ball by at most $9\cdot1.01\sqrt{3403\cdot164}\rho<0.000007$. Thus the invariant energy ranges remain disjoint. This proves the stated component counts as lower bounds.
