# Infrared error for a transverse ghost box

We use the momenta and units in [comparison.md](comparison.md). This estimate applies to the retained infrared regulator after removal of the ultraviolet pole. All finite calculations below use rationals in [cutoff.py](cutoff.py).

## 1. Localization at the four soft points

For each ordered cycle write $D_j=|k+q_j|^2$, $g=\prod_i(a_i\cdot(k+q_i))/\prod_i D_i$ and $H_j=(1+\rho^2D_j)e^{-\rho^2D_j}$. The scalar difference between the uncut and the regulated finite parts is

$$
\delta_\sigma=\frac8{\pi^2}\int_{\mathbb R^4}g(k)
\left[1-\prod_{j=1}^4(1-H_j)\right]d^4 k,\qquad
W-W_\rho=-\sum_\sigma T_\sigma\delta_\sigma .
$$

Unlike the common-polarization case, $g$ can have either sign. The distances between centres are $\sqrt{2}$ or 2. Choose a nearest centre $-q_j$ and put $r=|k+q_j|$. The factors at $j-1$ and $j$ have magnitudes bounded by $2r$ by transversality. Use the respective distances to their own centres for the other two factors, again with multiplier 2. The other three distances are at least $1/\sqrt2$, hence $|g|\le 2^4(\sqrt2)^4=64$.

In the disjoint balls $B_j$ of radius $1/2$ keep just $H_j$, and put the bracket equal to zero outside these balls. The omitted bracket lies between zero and $\sum_j H_j\mathbf1_{B_j^c}$. Integrate the latter against the absolute bound on $g$. With $t=\rho^2/4$ and $|S^3|=2\pi^2$ the error per cycle is at most

$$
2048\,\rho^{-4}e^{-t}(t^2+3t+3).
$$

## 2. Angular coefficients

On $B_j$ write $k=-q_j+r\omega$ for $\omega$ uniform on $S^3$. Set $v_i=q_i-q_j$ and $L_i=|v_i|^2$. Cancelling the soft denominator gives the rational function

$$
f_j(r,\omega)=
\frac{(a_{j-1}\cdot\omega)(a_j\cdot\omega)
\prod_{i\notin\{j-1,j\}} a_i\cdot(v_i+r\omega)}
{\prod_{i\ne j}(L_i+2r v_i\cdot\omega+r^2)} .
$$

Let $b_{j,n}=[r^{2n}]E_\omega f_j$. The average is even under $r\mapsto-r$ by changing $\omega$ to $-\omega$. To compute the coefficients, expand each regular reciprocal first in $2r v_i\cdot\omega$, keeping $(L_i+r^2)^{-m_i-1}$ at degree $m_i$, then expand the latter by the negative binomial formula. Only the finite Taylor jet through $2N$ is used. The moment of $2l$ linear forms with vectors $u_i$ obeys

$$
E_\omega\prod_{i=1}^{2l}(u_i\cdot\omega)
=\frac{1}{2l+2}\sum_{j=2}^{2l}
(u_1\cdot u_j) E_\omega\prod_{i\notin\{1,j\}}(u_i\cdot\omega).
$$

Indeed a standard four-dimensional Gaussian factors into independent direction and radius, with successive even radial moments in ratio $2l+2$. Gaussian integration by parts gives the numerator. The empty moment is one and odd moments vanish.

Extending each Taylor monomial's radial integral to infinity and putting $u=\rho^2r^2$ gives the approximation $\sum_{n=0}^N c_{\sigma,n}\rho^{-4-2n}$ with

$$
c_{\sigma,n}=8(n+3)(n+1)!\sum_j b_{j,n}.
$$

In particular the leading coefficient is $6$ times the sum over $j$ of $(a_{j-1}\cdot a_j)\prod_{i\notin\{j-1,j\}}(a_i\cdot v_i)/\prod_{i\ne j} L_i$. The six cycles in lexicographic order give $6,-3,3,-3,3,6$. In the collinear test of [#4807](https://github.com/OpenRSI-Foundation/physics-commons/issues/4807) the two remaining factors vanish at the soft point as well, so the fourth-power term is absent there.

## 3. Remainder and finite enclosures

Each denominator quadratic has roots of modulus $\sqrt{L_i}$. On the complex circle $|r|=1$ its reciprocal has modulus at most $(\sqrt2-1)^{-2}<6$. The numerator is bounded by $4\cdot6^2$ using $|a_i|\le2$ and $|v_i|\le2$. Thus the averaged function has modulus at most $31104$ on that circle. Cauchy's estimate and evenness bound the omitted terms on $0\le r\le1/2$ by $2\cdot31104\,r^{2N+2}$. Integrating the bound over all radii for the four centres costs at most

$$
64\cdot31104\,(N+4)(N+2)!\,\rho^{-2N-6}
$$

per cycle. Combine this and the localization error using the sum of the absolute colour weights. Finally remove the tails introduced by extending the Taylor monomial integrals. If $c_n=-\sum T_\sigma c_{\sigma,n}$ and $M_j=j!\sum_{l=0}^j t^l/l!$, the tail bound on the combined expression is

$$
e^{-t}\sum_{n=0}^N |c_n|\rho^{-4-2n}
\frac{M_{n+1}+M_{n+2}}{(n+3)(n+1)!}.
$$

This follows by integration by parts, since every cycle uses the same cutoff radius. Bound $e^{-t}$ from above by $2^{-\lfloor7t/5\rfloor}$ using $e>8/3$ and $(8/3)^5>2^7$. These bounds justify the asymptotic expansion to any fixed order. With $N=10$ and the primary projection, the first coefficients are $-12,-32/3,75/2$ and the resulting outward enclosures of **infinite minus finite** are

| $\rho$ | Lower | Upper |
|---|---:|---:|
| 16 | $-0.0001837325144069513$ | $-0.0001837325144016858$ |
| 32 | $-0.0000114539917922066$ | $-0.0000114539917922065$ |

In particular the sign of this correction is fixed at both lengths. The companion program checks all six directed orderings separately, including the equalities upon reversal. The integrated quantities at these lengths are obtained by interval subtraction in [check.py](check.py).
