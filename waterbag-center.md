# Central polydisc bound for the one-layer auxiliary star

Use \(H=e^{2h}-1\), \(z=1-t\) and the scaled variables of the one-layer program. Fix a real \(H_b\in[0,3.1]\). We give the bound for \(|H-H_b|\le2^{-8}\), \(|z|\le2^{-14}\). Define
\[
 E^2=G=1+Ht^2,\quad P=H\int_0^t w^4(1+Hw^2)^{-1/2}dw,\quad
 R=3\int_0^t w^2(1+Hw^2)^{1/2}dw=t^3 E-P .
\]
Use the principal square root. Integrate first to 1 along the real axis, then to \(t\). The radicand has real part above .995 throughout. Subscript \(b\) denotes values at \((H_b,1)\). Put \(v_b=R_b/3\) and \(W_b=2/[G_b(v_b+P_b)]\). Then
\[
 1/3\le v_b<.676,\qquad 0\le P_b\le .62,\qquad 0<W_b\le 6.
\]
Also
\[
 |G-G_b|<.0044,\qquad |P-P_b|<.0011,\qquad |R-R_b|<.0017 .
\]
For the last two inequalities the derivatives in \(H\) at \(t=1\) are bounded by .21 and .31. Indeed the pressure integrand derivative is \(w^4(1+Hw^2/2)/(1+Hw^2)^{3/2}\), and the density integrand derivative is \(3w^4/(2\sqrt{1+Hw^2})\). Use \(|1+Hw^2/2|\le (1+|1+Hw^2|)/2\). Along the final short segment use \(|P_t|<3.2\) and \(|R_t|<6.2\).

Set \(W=x/z\). On
\[
 |W/W_b-1|\le .03,\qquad |v-v_b|\le .002
\]
put \(F=2t(1-2HzWv)/[G(v+P)]\) and \(q=F/(2W)-1/2\). The original differential system for a bounded regular solution is equivalent to
\[
 W(z)=\int_0^1 F(uz)du,\quad
 v(z)=v_b+\int_0^1 u^{1/2}\big[(R-R_b)/2+q(R-3v)\big] (uz)du.
\]
We have \(|2HzWv|<.0016\), \(|(G-G_b)/G_b|<.0044\) and \(|(v+P)/(v_b+P_b)-1|<.0093\). The four factors of \(F/W_b\) therefore give \(|F/W_b-1|<.017\), whence \(|q|<.025\). The displayed operator maps the box strictly inside itself. In the second row the displacement is at most \((2/3)(.0017/2+.025\cdot .0077)<.0007\).

In the sup norm scaled by the two box radii, \(F/W_b\) has Lipschitz constant below .0065. Indeed the increment of \(2HzWv\) per unit distance is at most \(2(3.104)2^{-14}6(.03\cdot.678+1.03\cdot.002)<.000052\), and the denominator factor contributes at most \(1.017\cdot .002/(1/3-.0031)\). Consequently the Lipschitz constant for \(q\) is below .020. The operator's scaled Lipschitz bound is at most
\[
 \max\{.0065/.03,\quad (2/3)(.020\cdot.0077+.025\cdot.006)/.002\}<.22.
\]
The analytic fixed point satisfies \(|x|,|v|,|P|<2\) on this polydisc. Using the center polynomial through degree ten at \(z=2^{-20}\) leaves, in the coefficient of \((H-H_b)^j\), an error bounded by
\[
 2\cdot 2^{8j}\frac{2^{-66}}{1-2^{-6}}<2^{-64+8j},\qquad 0\le j\le2.
\]
On the real initial segment one also has \(0\le x\le 15\cdot2^{-20}\), \(.2\le v\le .8\), \(0\le P\le1\). These suffice for an interval integration of the energy over the omitted central segment.
