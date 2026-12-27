# An alternative pair estimate for the daisy

We give an alternative proof of (7.21) for the exact density bound, using the same transition weights as in Section 7.4 but taking $k=40$. The main proof uses $k=36$. Here we treat pairs of profiles missing at least two edges by averaging over a link.

Keep $b=147/500$ and put $\zeta=1-3k/175=11/35$. For each bad profile $X$ set

$$
a_X= 10^{-8}\left\lfloor10^8\sqrt{\frac{kb L_X}7}\right\rfloor,\qquad
 z_X= 10^{-3}\left\lfloor10^3
 \sqrt{\frac7b\left(h_X^2-\frac{(h_X-a_X)_+^2}{\zeta}\right)}\right\rfloor.
$$

The program [verify_top.py](verify_top.py) checks with integers that the second radicand is positive. Call $X$ light if $\delta_X=1$ and heavy otherwise. For each heavy profile the program verifies

$$
\frac{49}6+\frac12\|\mathbf C(X)\|^2\le z_X^2.                    \tag{1}
$$

For two profiles, write $I(X,Y)= \{i\colon N_X(i)\cap N_Y(i)\text{ is independent in }P_i\}$. Let $R(X,Y)$ be the largest size of a set $J\subseteq I(X,Y)$ such that both $X[J]$ and $Y[J]$ are triangle-free. This is the quantity $\alpha(X,Y)$ in (7.19) of the paper. When at least one profile is light the program checks

$$
7R(X,Y)-\frac{49}2+\frac12\mathbf C(X)\cdot \mathbf C(Y)\le z_X z_Y .           \tag{2}
$$

There are three light orbits with $252$ labeled graphs in total. By symmetry one graph of a pair may be fixed at an orbit representative. The program makes $756$ comparisons of two light profiles, $16\,303$ tests for mixed pairs and $741$ tests of heavy profiles. For some mixed orbit pairs, $R\le7$ and the rearrangement inequality for sorted coordinate vectors suffice for all labelings at once.

For $g>0$ use a bar for the conditional mean on $B$. We claim that

$$
Z(B)\le \bar z^2.                  \tag{3}
$$

Indeed, for two independent draws $y,z$ from $B$ with profiles $X,Y$, the argument before (7.19) of the paper gives $\sum_i W(t_i,y,z)\le R(X,Y)$, including $y=z$. For pairs with at least one light profile, (2) therefore gives

$$
 7\sum_i W(t_i,y,z)-\frac{49}2+\frac12\mathbf C(X)\cdot \mathbf C(Y)\le z_Xz_Y .
$$

The mean of the left side over all pairs is $Z(B)$. It remains to bound its mean conditional on both profiles being heavy, provided this event has positive probability. The two vertices are then independent draws from the law on vertices with heavy profiles. Under this law each link of a representative has ordered density at most $2/3$ by Lemma 2.2. Since $7\cdot7\cdot(2/3)-49/2=49/6$, the conditional mean on these pairs is at most

$$
 \frac{49}6+\frac12\|\mathbb E[\mathbf C(X)\mid\mathrm{heavy}]\|^2
 \le\left(\mathbb E\!\left[\sqrt{\frac{49}6+\frac12\|\mathbf C(X)\|^2}\mid\mathrm{heavy}\right]\right)^2
 \le\big(\mathbb E[z_X\mid\mathrm{heavy}]\big)^2 .
$$

The first inequality uses the triangle inequality for $(\sqrt{49/6},\mathbf C(X)/\sqrt2)$ and the second uses (1). Weight this bound by the square of the heavy proportion and add the other pairs. Independence gives $\mathbb E[z_Xz_Y]=\bar z^2$, proving (3).

By the rounding in the definition of $z_X$, the vector $(\sqrt{b/7}\,z_X,(h_X-a_X)_+/\sqrt\zeta)$ has norm at most $h_X$. The triangle inequality and the convexity of the positive part give

$$
 \frac b7\bar z^2+\frac{(\bar h-\bar a)_+^2}\zeta\le\bar h^2 .
$$

Since $\bar a\le\mathbb E_{y\mid B}\big[\sqrt{kbL_X/7}\big]\le\sqrt{kb\bar L/7}$, (3) gives

$$
\frac b7 Z(B)\le \bar h^2-
                 \frac{(\bar h-\sqrt{kb\bar L/7})_+^2}{\zeta}.          \tag{4}
$$

Put $t= g/s$ and $A= H_*^2+bD$. For $g>0$ we have $H_*=g\bar h$ and $s\Lambda=g^2\bar L/t$. Substituting $D=(s\Lambda-g^2 Z(B))/7$ and using (4) gives

$$
A\ \ge\ g^2\left[\frac{b\bar L}{7t}
              +\frac{(\bar h-\sqrt{kb\bar L/7})_+^2}{\zeta}\right]>0.
$$

Apply Cauchy's inequality with weights $kt,\zeta$ to get

$$
 \bar h^2\le\left(\sqrt{\frac{kb\bar L}7}+(\bar h-\sqrt{\frac{kb\bar L}7})_+\right)^2
 \le(kt+\zeta)\frac A{g^2}.
$$

Equivalently,

$$
\frac{H_*^2}{A}\le \zeta+kt.                    \tag{5}
$$

At $g=0$ we have $D=H_*=0$, so $A=0$. Thus $A\ge H_*^2/(\zeta+kt)$ in this case as well as in (5). Since $\zeta+kt=1+k(g/s-3/175)$, we have recovered (7.21) for $k=40$. Section 7.4 then gives the same density bound.
