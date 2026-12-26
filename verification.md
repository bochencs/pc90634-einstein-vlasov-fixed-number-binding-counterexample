# Certified reference stars for assertion (W)

This verifies the auxiliary waterbag calculation for PC-90634. The calculation concerns the regular static family at phase density \(3/(16\pi^2)\) below its cutoff \(E_c\). It also evaluates the single-layer integral \(\mathcal Q_w\) of Lin and Wang, arXiv:2612.26846, Chapter 11, equation labelled “early:energy”, with \(\beta_{\rm layer}=\delta_0\) and test function \(F=1\). The step law enters only these static equations and this scalar integral.

## Result

Write \(h=\log E_c-\mu(0)\), \(C=M_c/R_c\) and \(\ell(h)=-\tfrac12\log(1-2C)\). Set \(H=e^{2h}-1\) **in this verification only**. The program [waterbag.cpp](waterbag.cpp) proves
\[
\begin{aligned}
 1-2m/r &> 1/2 &&(0<h\le 7/10),\\
 \ell'(h)&>1/8 &&(0\le h\le7/20),\\
 \ell'(h)&>-1/2 &&(0\le h\le7/10),\\
 199/1024&<\ell'(7/20)<200/1024,\\
 -55/1024&<\ell'(7/10)<-53/1024,\\
 -18/1024&<2 H^{1/4}\mathcal Q_w<-13/1024 &&(h=7/20).
\end{aligned}
\]
The solutions reach a finite transversal surface for each \(h>0\) in this range. The \(h=0\) endpoint uses the regular scaled limit.

## Fixed domain and energy

Let \(y_c=\log E_c-\mu(r)\), \(u=\sqrt{e^{2y_c}-1}\), \(t=u/\sqrt H\), \(z=1-t\), \(x=r^2\sqrt H\) and \(v=m/(r^3H^{3/2})\). Thus \(0\le z\le1\). With \(G=1+Ht^2\), \(e=\sqrt G\), write the density and pressure including \(4\pi\) as \(H^{3/2}R\) and \(H^{3/2}P\). The layer formulas give
\[
 P=H\int_0^t \frac{w^4\,dw}{\sqrt{1+Hw^2}},\qquad
 R=3\int_0^t w^2\sqrt{1+Hw^2}\,dw=t^3e-P.
\]
Using \(m_r=r^2H^{3/2}R\) and \(-r(y_c)_r=(m/r+r^2H^{3/2}P)/(1-2m/r)\) yields
\[
 D=1-2Hxv,\qquad
 x_z=f=\frac{2tD}{G(v+P)},\qquad
 2xv_z=f(R-3v),\qquad eP_z=-Ht^4.
 \tag{1}
\]
At \(z=0\) use \(x=0,\ v=R/3\). These scaled equations extend regularly in the parameter \(H\) through zero. At \(z=1\), \(C=Hxv\) and \(\ell'=2(1+H)C_H/(1-2C)\). The positivity checks below imply \(x_z>0\) for \(0<z<1\) and \(x(1),v(1)>0\). Thus \(R_c\) is positive and finite for \(h>0\). At that surface \((y_c)_r=-C/(R_c(1-2C))<0\). The exterior has constant mass, so \(D\) increases there.

For the energy put
\[
 A=t^3 e,\quad \tau=Hx(v+P)/D,\quad V=Ht^2/G,\quad
 Z=HxA/D,\quad T=V-\tau,\quad B=VZ .
\]
The physical layer moment denoted by \(A\) in Lin and Wang is \(H^{3/2}A\). Hence \(Z\) is that moment times \(r^2/D\). The angular average of \((T-c^2B)^2\) is \(T^2-2TB/3+B^2/5\). Substituting \(r^2\,dr=H^{-3/4}\sqrt{x}f\,dz/2\) gives exactly the integral evaluated in the code,
\[
 2H^{1/4}\mathcal Q_w=
 \int_0^1 \frac{\sqrt{x}\,f\sqrt D}{e}
 \left[3Ge\,t\left(T^2-\frac{2TB}{3}+\frac{B^2}5\right)
       -H(1+2\tau)ZA\right] dz .
 \tag{2}
\]
For the limiting step law, (2) only evaluates the scalar integral. Passing to negative energy for a smooth admissible law requires a separate argument.

## Center control

For each real \(H_b\in[0,392/128]\), take \(|H-H_b|\le2^{-8}\), \(|z|\le2^{-14}\). A subscript \(b\) denotes evaluation at \(H_b,t=1\). Use the principal root and integrate first to \(1\), then to \(t\). The radicand has real part greater than \(0.995\). We have
\[
 1/3\le v_b=R_b/3<0.676,\quad 0\le P_b\le0.62,\quad
 0<W_b=\frac{2}{G_b(v_b+P_b)}\le6.
\]
The deviations satisfy
\[
 |G-G_b|<0.0044,\qquad |R-R_b|<0.0017,\qquad |P-P_b|<0.0011.
\]
Indeed along \(t=1\) the integrals give \(|R_H|<0.31\) and \(|P_H|<0.21\). For the latter, the derivative integrand is \(w^4(1+Hw^2/2)/(1+Hw^2)^{3/2}\), with \(|1+Hw^2/2|\le(1+|1+Hw^2|)/2\). On the last segment \(|R_t|<6.2\), \(|P_t|<3.2\).

Write \(W=x/z\), \(q=f/(2W)-1/2\), evaluating \(f\) with \(x=zW\). The regular integral system is
\[
 W(z)=\int_0^1 f(sz)\,ds,\quad
 v(z)=v_b+\int_0^1 s^{1/2}\left[(R-R_b)/2+q(R-3v)\right](sz)\,ds.
 \tag{3}
\]
To get the second equation, multiply \(z(v-v_b)_z+\frac32(v-v_b)=(R-R_b)/2+q(R-3v)\) by \(z^{1/2}\) along a ray and integrate. In the box \(|W/W_b-1|\le0.03\), \(|v-v_b|\le0.002\), one has
\[
 |1-D|<0.0016,\quad
 |(v+P)/(v_b+P_b)-1|<0.0093,\quad
 |f/W_b-1|<0.017,\quad |q|<0.025.
\]
For example \(f/W_b=tD(G_b/G)(v_b+P_b)/(v+P)\). The displacement in the second row of (3) is bounded by \((2/3)(0.0017/2+0.025\cdot0.0077)<0.0007\).

Use the sup norm divided by the two box radii. Per unit distance, the change in \(D\) is at most \(2(3.104)2^{-14}6(0.03\cdot0.678+1.03\cdot0.002)<0.000052\). This gives a Lipschitz bound for \(f/W_b\) of
\[
 1.017\left(\frac{0.000052}{1-0.0016}+\frac{0.002}{1/3-0.0031}\right)<0.0065 .
\]
That for \(q\) is below \(0.0065/(2\cdot0.97)+1.017\cdot0.03/(2\cdot0.97^2)<0.020\). The scaled Lipschitz constant of (3) is bounded by
\[
 \max\{0.0065/0.03,\ (2/3)(0.020\cdot0.0077+0.025\cdot0.006)/0.002\}<0.22.
\]
Uniform contraction gives a unique regular solution holomorphic in the interior of this polydisc. At \(z=0\), (3) implies \(W=f\) and \(v=R/3\), including complex \(H\). Thus \(|x|,|v|,|P|\le2\) throughout. Cauchy's estimates bound the omitted terms after degree ten at \(z_0=2^{-20}\) in each normalized derivative \(\partial_H^j/j!\), \(j=0,1,2\), by
\[
 2\cdot256^j\,\frac{(2^{-6})^{11}}{1-2^{-6}}<2^{-64}256^j.
\]
For the first real segment \(0\le z\le z_0\), the box gives \(0\le x\le 15z_0\), \(0.2\le v\le0.8\), \(0\le P\le1\) and \(D>1/2\). Its contribution to (2) is bounded by the interval integrand times \(z_0\).

## Initial coefficients and interval propagation

Each coefficient carries the triple \((u,u_H,u_{HH}/2)\). Products use truncated convolution. Quotient and square-root recurrences follow by multiplying back and squaring. All intervals enclose real quantities.

At \(t=1\), expand \((1-\beta(1-w^2))^{-1/2}\), \(\beta=H/(1+H)\), under the pressure integral. This gives
\[
 P=\frac{H}{\sqrt{1+H}}\sum_{n\ge0} a_n\beta^n,\qquad
 a_0=1/5,\quad a_{n+1}/a_n=(2n+1)/(2n+7).
\]
The ratio follows by integrating \(w^4(1-w^2)^n\) using the beta integral. Since \(0\le\beta\le392/520<0.76\), the tail after \(184\), including its first two normalized \(\beta\) derivatives, is bounded by \(6\cdot185^2(0.76)^{183}\). The successive ratios in the majorant \(n^2(0.76)^{n-2}\) are below \(5/6\). The code propagates this bound through \(\beta_H,\beta_{HH}/2\).

The function named *series* solves (1) coefficient by coefficient in \(z\). At the center \(x_0=0\), \(R_0-3v_0=0\), and \(x_1=f_0\). Thus for \(n\ge1\),
\[
 (2n+3)f_0v_n=f_0R_n+
 \sum_{j=1}^{n-1}
 \left[f_j(R_{n-j}-3v_{n-j})-2(n-j)x_{j+1}v_{n-j}\right].
\]
After finding \(v_n\), form \(f_n\) and \(x_{n+1}=f_n/(n+1)\). Away from the center, the ordinary recurrence instead divides the equation for \(v_{n+1}\) by \(2(n+1)x_0\).

For each step of length \(d\), *enclosure* bounds \(P\) and both normalized derivatives using its explicit right-hand side on the entire step. For \(x,v\) and their derivatives it checks that the initial intervals plus \([0,d]\) times the right-hand sides lie strictly inside the proposed box. All denominators are positive there. The first-exit argument and local continuation for the smooth augmented system give existence and enclosure through the step. Failed box estimates only trigger a shorter step. The program checks increasing contiguous endpoints ending exactly at one.

For each normalized derivative of each variable, *advance* uses Taylor coefficients through order nine at the left endpoint, with the tenth coefficient evaluated on the whole enclosed step multiplied by \(d^{10}\). Taylor's theorem applies separately to these scalar components. The expression for the first two terms of the \(v\) update is algebraically recentered at the componentwise midpoints. The energy uses the entire box in (2), multiplied by the step length.

For each parameter interval the same integrations run at its midpoint \(H_m\). If \(u_0,u_1\) denote the midpoint value and first derivative enclosures, \(u_2\) encloses \(u_{HH}/2\) on the whole parameter interval, and \(\Delta=H-H_m\), the endpoint intersections use
\[
 u\in u_0+\Delta(u_1+\Delta u_2),\qquad
 u_H\in u_1+2\Delta u_2.
\]
The mean-value and Taylor formulas justify these intersections regardless of the step partitions chosen on other parameter intervals.

## Reproduction

Compile in IEEE 754 binary64, round to nearest, with gradual underflow and correctly rounded elementary arithmetic and square root. The arithmetic expands each scalar interval endpoint by one neighboring binary64 number in the outward direction. All comparison thresholds for the final claims are dyadic rationals. Only those checked inequalities enter the proof. Decimal output is diagnostic.

~~~sh
clang++ -O3 -std=c++20 -ffp-contract=off -fno-fast-math waterbag.cpp -o check
./check
~~~

The run recorded in [check.txt](check.txt) used Apple Clang 21 on arm64. It covered all 392 adjacent closed intervals \([i/128,(i+1)/128]\) with 109,496 accepted steps. An independent build with undefined-behavior sanitization at optimization level 2 produced byte-identical output. The first 130 intervals suffice through \(h=7/20\). The other 262 suffice through \(7/10\). For the two endpoint evaluations, the code encloses \(e^{2h}-1\) through term 28 with tail bounded by twice term 29. It uses finer steps for the energy integral. No numerical libraries or external data files are required.
