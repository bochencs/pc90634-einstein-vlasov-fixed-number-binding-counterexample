# A fixed-number Einstein–Vlasov sequence with an unstable compact core on the rising binding curve

**Claim.** There exists a regular fixed-number graph of compact isotropic stars for which the radial group on the accessible space has an exponentially growing mode strictly before the first strict binding maximum. In fact the binding slope is positive all the way through the unstable star. This gives a counterexample to PC-90634 and to Conjecture 8.1 of Zhiwu Lin and Yucong Wang, *Binding Energy and Radial Stability in the Einstein–Vlasov System*, arXiv:2612.26846v1. All external equation numbers and theorem numbers below refer to that work.

The distribution has a dense inner component and a very dilute extended component. The latter carries almost all the particle number away from the inner region. The leading contribution to the binding fraction at any fixed positive inner depth depends on the surface redshift of the inner component. A perturbation supported near the inner component already has negative energy while this redshift is rising. Sections 2–5 justify these statements on a single graph with fixed law, amplitude and number. Section 6 proves the instability and the order of the two events.

## 1. The auxiliary assertion and the law

Write $\epsilon_v=\sqrt{1+|v|^2}$, $r=|x|$, $w=x\cdot v/r$ and $E=e^\mu\epsilon_v$. We use the convention of Lin–Wang (8.1)–(8.3) with $A_0=3/(16\pi^2)$ as in their Chapter 11. The physical family and its observables are
\[
 f_{\kappa,a}=A_0\Phi\big(a(1-E/E_0)_+\big),\quad
 n=\int f_{\kappa,a}\,dv,\quad \rho=\int \epsilon_v f_{\kappa,a}\,dv,\quad
 P_{\rm phys}=\int \frac{w^2}{\epsilon_v} f_{\kappa,a}\,dv.
\]
We take $\mu(\infty)=0$, $D=e^{-2\lambda}=1-2m/r$, $\kappa=\log E_0-\mu(0)$ and
\[
 M=m(R_{\rm surf}),\quad
 N=4\pi\int_0^{R_{\rm surf}}\frac{r^2 n}{\sqrt D}\,dr,\quad
 b=1-M/N .
\]
Hats restrict functions to the number level $N=N_*$. In the static rescalings of Sections 2–5, the letters $v,w$ denote scalar variables unrelated to momentum.

Consider the reference constant-density distribution in phase space $f=A_0{\bf1}_{E<E_c}$. At intrinsic depth $h=\log E_c-\mu(0)>0$, denote its mass and radius by $M_c,R_c$ and set
\[
 \ell(h)=-\tfrac12\log(1-2M_c/R_c).
\]
The reference distribution is only used in integrals and static equations. In particular it need not define the linear evolution. In the occupied region put $y_c=\log E_c-\mu$, $e=e^{y_c}$, $u=\sqrt{e^2-1}$ and $D=1-2m/r$. The reference equations are
\[
 4\pi n=u^3,\quad 4\pi P_{\rm phys}=\int_0^u\frac{t^4\,dt}{\sqrt{1+t^2}},
 \quad 4\pi(\rho+P_{\rm phys})=eu^3,\quad
 m'=4\pi r^2\rho,\qquad -ry_c'=\tau=\frac{m/r+4\pi r^2P_{\rm phys}}D.
\]
Start at $y_c(0)=h$, $m(0)=0$ and stop at the first zero of $y_c$. To specify the scalar stability calculation, set
\[
 V=\frac{u^2}{e^2},\qquad Z=\frac{r^2eu^3}{D},\qquad T=V-\tau,\qquad W=VZ.
\]
The single-layer integral with constant trial factor is
\[
 \mathcal Q_w=\int_0^{R_c}\frac{r^2\sqrt D}{e}
 \left(3e^3u\,[T^2-2TW/3+W^2/5]-(1+2\tau)Zeu^3\right)\,dr.
\]
The three coefficients in the square bracket come from averaging $(T-W\cos^2\vartheta)^2$ over velocity directions. Call the following finite assertion (W).

* The regular reference solutions on $0<h\le h_f=7/10$ reach transversal surfaces and have $2m<r$. One has $\ell'>0$ on $[0,h_i]$, $h_i=7/20$, $1+\ell'>0$ on $[0,h_f]$, and $\ell'(h_f)<0$. The endpoints at zero use the Newtonian extension.
* At $h=h_i$ the integral $\mathcal Q_w$ of Lin–Wang (11.11), with single layer $\beta_{\rm layer}=\delta_0$ and $F=1$, is strictly negative.

The [reference calculation](verification.md), [interval verifier](waterbag.cpp) and [recorded results](check.txt) establish (W). They use the variable $e^{2h}-1$, cover it by 392 adjacent closed intervals from zero through $392/128$, and check the endpoint enclosures separately. In fact $D>1/2$, $\ell'>1/8$ through $h_i$ and $\ell'>-1/2$ through $h_f$. The key endpoint bounds are
\[
 -55/1024<\ell'(h_f)<-53/1024,\qquad
 -18/1024<2(e^{2h_i}-1)^{1/4}\mathcal Q_w<-13/1024.
\]
The positive factor multiplying $\mathcal Q_w$ comes from the change of radial variable in the reference calculation. This finite check is the only computer-assisted part of the proof.

For small positive $\varepsilon,\sigma$ take
\[
 \Phi(z)=\varepsilon^2 z^2+J_\sigma(z-1),\qquad
 J_\sigma(t)=\frac{(t_+)^3}{\sigma^3+(t_+)^3},\qquad
 N_*=\frac C\varepsilon,\quad S=\infty .
\]
Throughout take $C\to\infty$, $\varepsilon=C^{-5}$ and $\sigma=C^{-1}$. The counterexample uses a single sufficiently large finite $C$. This law is $C^2$ and has positive derivative on $(0,\infty)$.

Write $y=\log E_0-\mu$. Parameterize the stars by
\[
 \kappa=h(1+\beta),\qquad
 a=(1-e^{-h\beta})^{-1},\qquad A=ha,\qquad h>0,\quad\beta>0.
\]
The central depth relative to the inner cutoff is exactly $h$. The level $y=h\beta$ is the edge of the component $J_\sigma$. We shall solve for $\beta$ on $0<h\le h_f$. On the resulting graph,
\[
 \kappa=h+\ell(h)+o(h),\qquad
 \widehat b=\frac{\varepsilon h^{7/4}}C\,[B_c(h)+o(1)]
       +\frac{h^4}{C^4}\left[
       B_o N_o^3\left(\frac{1-e^{-\ell(h)}}h\right)^4+o(1)\right]. \tag{1}
\]
Here $B_c$ is $C^1$, $B_c(0)>0$ and $B_o,N_o>0$. In (1) all $o(1)$ are uniform including $h\,d/dh$ after division by the displayed prefactors. The first term controls the derivative very close to zero for fixed $C$. This precision is needed because the limiting halo calculation alone does not determine the sign there.

## 2. Interior scales and the inner component

Use $s=h^{1/4}r$, $v=y/h$, $p=m/h^{3/4}$, $D=1-2hp/s$. Write
\[
 4\pi\rho=h^{3/2}G,\quad 4\pi n=h^{3/2}J,\quad
 4\pi P_{\rm phys}=h^{5/2}P,\quad G-J=hK.
\]
Here $p$ denotes the scaled mass and $P_{\rm phys}$ the pressure. In addition use $n_s=N(<r)/h^{3/4}$ and $b_s=(N(<r)-m(r))/h^{7/4}$, where the subscripts denote cumulative quantities. The equations are
\[
 \frac{dp}{ds}=s^2G,\qquad
 \frac{dv}{ds}=-\frac{p+hs^3P}{s^2D},\qquad
 \frac{dn_s}{ds}=\frac{s^2J}{\sqrt D},\qquad
 \frac{db_s}{ds}=s^2\left(\frac{2pJ}{s\sqrt D(1+\sqrt D)}-K\right). \tag{2}
\]
The last formula avoids subtraction of nearly equal mass and number. For the quadratic component the contributions are exactly
\[
 (G,J,P,K)=\varepsilon^2 A^2
 ( v^{7/2}G_2(hv),v^{7/2}J_2(hv),
   v^{9/2}P_2(hv),v^{9/2}K_2(hv)). \tag{3}
\]
Use positive parts for negative $v$. The functions on the right are positive and analytic for nonnegative finite argument. Indeed substitution $|v_{\rm particle}|=\sqrt{e^{2hv}-1}\,t$ in the momentum integrals gives this factorization. Rationalize both the energy deficit and $\epsilon_v-1$ before removing powers. Also $G_2(0)=J_2(0)$ and $K_2(0)=3P_2(0)/2$.

The regular data of (2) at $s=0$ are $v(0)=1+\beta$ and all cumulative variables zero. At the first level $v=\beta$ write its radius in $s$ as $R$ and its cumulative values as $(p_R,n_R,b_R)$. Uniformly on compact positive $\beta$ intervals and $0\le h\le h_f$ these four functions converge in $C^1(h,\beta)$ to the corresponding scaled reference values
\[
 (R_w(h),p_w(h),n_w(h),B_c(h)).
 \tag{4}
\]
In particular the limits do not depend on $\beta$.

To justify (4), write $u=v-\beta$. The inner occupied distribution has argument
\[
 z-1=L\,\frac{1-e^{-hu}\epsilon_v}{h},
 \quad L=\frac{h}{e^{h\beta}-1}.
\]
Use an integral of waterbag layers labeled by $t=z-1\ge0$ with measure $J_\sigma'(t)\,dt$. The scaled depth available to a layer is
\[
 u+h^{-1}\log(1-ht/L).
\]
Only $0\le t\le L(1-e^{-hu})/h$ contributes. At $h=0$ take the continuous formula. Each layer contributes to $G,J$ a factor equal to the positive part of this scaled depth to power $3/2$ times a smooth function of the physical depth. For $P,K$ the power is $5/2$. On bounded $u$ intervals the active layers stay a uniform distance from $ht/L=1$. Setting inactive contributions to zero gives jointly continuous kernels and first partial derivatives in $(h,\beta,u)$ on a fixed compact $t$ interval. The measures converge weakly to the unit atom at zero. Uniform continuity gives uniform convergence including first derivatives. The outer law contributes $O(\varepsilon^2)$ there. Regular central dependence follows by inserting $p(s)=\int_0^s x^2G\,dx$ into the equation for $v$. The integral map on a small interval has Lipschitz constant $O(s^2)$ including a uniform $D$ bound from below. Ordinary dependence away from zero and transversality then give (4). For the Newtonian endpoint the reference problem reduces to the regular Lane–Emden equation of index $3/2$, with finite simple first zero by Lemma 9.1. In particular $R_w,p_w$ are bounded above and away from zero. The function
\[
 l(h)=\ell(h)/h=-\log(1-2hp_w/R_w)/(2h)
\]
extends as a positive $C^1$ function.

The Newtonian binding factor $B_c(0)$ is positive. In fact in the limiting star $P'=-Gp/s^2$ and $K=3P/2$, where the prime denotes $s$ differentiation. Thus $\int sGp\,ds=3\int s^2P\,ds$ and the last equation in (2) gives $B_c(0)=(3/2)\int s^2P\,ds>0$. The same identities apply to the regular quadratic Newtonian star.

## 3. Matching across the region outside the inner component

In the exterior of the component $J_\sigma$ use $x=s/R$. Fix a free parameter $0<d<d_0<1$ and set $T=\varepsilon^{-1/3}/d$. On $1\le x\le T$ solve the equations with $p(1)=p_R$ and $v(T)=d$, using only (3). At this stage $v(1)=\beta$ is an equation still to be imposed. In this section uniform estimates include the three separate derivatives
\[
 h\partial_h,\quad\partial_\beta,\quad d\partial_d
 \tag{5}
\]
with $x$ fixed except for values evaluated at moving endpoints. Choose a fixed compact positive interval of $\beta$ whose interior contains all $l(h)+d$ for $0\le h\le h_f$, $0\le d\le d_0$.

The two integral equations are
\[
 \begin{split}
 p(x)&=p_R+\varepsilon^2 A^2R^3\int_1^x z^2 v^{7/2}G_2(hv)\,dz,\\
 v(x)&=d+\int_x^T
 \frac{p+h\varepsilon^2 A^2R^3 z^3 v^{9/2}P_2(hv)}
 {Rz^2(1-2hp/(Rz))}\,dz .
 \end{split} \tag{6}
\]
For the norm $\sup_{1\le x\le T}(|v(x)|/(d+1/x))$ on this interval, insert the first equation into the second. On a fixed sufficiently large ball, with positive parts used in the nonlinearities, the key bound is
\[
 \varepsilon^2\int_1^T z^2(d+1/z)^{7/2}\,dz
 \le C_1(\varepsilon^2+\varepsilon d^{1/2})\le C_2\varepsilon .
 \tag{7}
\]
The same estimate bounds the increment in $p$, its Lipschitz constant in that norm, and the pressure numerator $h\varepsilon^2 A^2R^3 z^3 v^{9/2}P_2(hv)$ pointwise with its Lipschitz constant. For the last claim use $\sup_{1\le z\le T}\varepsilon^2 z^3(d+1/z)^{9/2}=O(\varepsilon)$. The reference $D$ has a positive minimum, so the denominators stay separated from zero. The second map differs from its vacuum value by $O(\varepsilon/x)$ with Lipschitz constant $O(\varepsilon)$ in the weighted norm. It maps the ball to itself and is a contraction. The solution satisfies $v\ge d$.

These estimates extend to (5). For clarity, differentiating at fixed $x$ is justified for each finite interval by first rescaling to a fixed interval and using differentiability of the contraction. The boundary term from the second integral for $d\partial_d$ has size $O(1/T)$, bounded by a constant times the weight $d+1/x$. The first integral has fixed lower endpoint. The linear operator on the unknown derivative has the same contraction bound. Thus $|\partial v(x)|\lesssim d+1/x$ for each derivative in (5), and (7) controls differentiated mass increments. At $x=T$ the moving upper endpoint in a cumulative integral contributes at most $O(\varepsilon^2T^3 d^{7/2})=O(\varepsilon)$ to its derivative. For the binding integral its integrand has one more bounded factor, either $p/(Rx)$ or $v$. Denote the cumulative quantities at $T$ by $(p_T,n_T,b_T)$. We obtain, including (5),
\[
 \begin{split}
 (p_T,n_T,b_T)&=(p_R,n_R,b_R)+O(\varepsilon),\\
 v(1)&=d-\frac{\log(1-2hp_R/R)}{2h}+O(\varepsilon+1/T)
      =d+l(h)+o(1).
 \end{split} \tag{8}
\]
Here the vacuum integral from $1$ to infinity gives the logarithm, and its omitted tail and moving-end derivative are $O(1/T)$. The constants above are independent of $d$ down to zero.

Since $\partial_\beta v(1)=o(1)$, the condition $v(1)=\beta$ gives a unique nearby $C^1$ function
\[
 \beta=\beta(h,d)=l(h)+d+o(1)
 \tag{9}
\]
including the weighted $h,d$ derivatives. Positivity of the radial force keeps $v\le\beta$ throughout this segment, so (3) is the full matter contribution there.

## 4. The outer star

Beyond $x=T$ put
\[
 t=\varepsilon A d^{5/4}s,\quad \theta=v/d,\quad
 U=\varepsilon A d^{1/4}p,\quad \alpha=hd.
\]
Then
\[
 \frac{dU}{dt}=t^2\theta^{7/2}G_2(\alpha\theta),\qquad
 \frac{d\theta}{dt}=-\frac{U+\alpha t^3\theta^{9/2}P_2(\alpha\theta)}
                            {t^2(1-2\alpha U/t)}. \tag{10}
\]
Write the data at the matching point as
\[
 t_0=\varepsilon^{2/3}ARd^{1/4},\quad
 \theta(t_0)=1,\qquad U_0=\varepsilon A d^{1/4}p_T.
\]
In particular $U_0/t_0=O(\varepsilon^{1/3})$ including (5). Define $\mathcal N,\mathcal D$ as the exterior cumulative number and binding integrals, starting at zero at $t_0$, computed by the last two equations of (2) with $s,p,h$ replaced by $t,U,\alpha$ and
\[
 (J,K)=\big(\theta^{7/2}J_2(\alpha\theta),
          \theta^{9/2}K_2(\alpha\theta)\big).
\]
Take their values at the first zero of $\theta$. As $d,\varepsilon\to0$ we have uniformly, including (5),
\[
 (\mathcal N,\mathcal D)=(N_o,B_o)+O(\alpha+\varepsilon^{1/3}), \tag{11}
\]
where $N_o,B_o>0$ are the integrals for the regular Newtonian solution of index $7/2$ with $\theta(0)=1$. This solution has a finite transversal first zero by Lemma 9.1 for $1<n<5$, after rescaling the radial coordinate by $\sqrt{G_2(0)}$. Positivity of the binding integral follows as in Section 2.

Here are details of the estimates at the moving inner endpoint. On $[t_0,t_*]$ for fixed small $t_*$ insert the mass integral in the equation for $\theta$. On $|\theta-1|\le1/2$ the bounds are
\[
 U\le U_0+c t^3,\qquad
 \int_{t_0}^{t_*} U t^{-2}\,dt\le U_0/t_0+c t_*^2.
\]
Consequently the denominator $1-2\alpha U/t$ stays positive. The integral map is a contraction with constant $O(t_*^2)$, since the mass difference at $t$ is $O(t^3\|\Delta\theta\|_\infty)$. The map differs from the regular Newtonian one restricted to this interval by $O(\alpha+U_0/t_0+t_0^2)$, including the omitted regular central mass $O(t_0^3)$ under the $t^{-2}$ integration. For a derivative in (5) the data satisfy
\[
 |\partial t_0|\lesssim t_0,\quad
 |\partial U_0|\lesssim U_0,\quad |\partial\alpha|\le\alpha.
\]
Thus the moving lower endpoint terms in the mass and potential equations are respectively $O(t_0^3)$ and $O(U_0/t_0+t_0^2)$. Differentiation of the remaining coefficients at fixed $\theta$ gives the same $O(\alpha+U_0/t_0+t_0^2)$ majorant for the potential map. Its contraction estimate bounds the unknown derivative of $\theta$ by this quantity. The difference in $U/t$ from the Newtonian value, and its derivatives, have the same bound. These estimates also control both cumulative integrals because $U$ enters there only via $U/t$. For example the mass variation before absorption obeys
\[
 |\partial U(t)|\lesssim U_0+t_0^3+t^3\big(\alpha+\|\partial\theta\|_\infty\big).
\]
Its integral against $t^{-2}$ up to $t_*$ is bounded by $O(\alpha+U_0/t_0+t_0^2)+O(t_*^2)\|\partial\theta\|_\infty$. On a fixed interval from $t_*$ through the Newtonian zero, extend powers by their positive parts. Continuously differentiable dependence and transversality give (11) and a nearby simple first zero. More explicitly the vector fields are uniformly Lipschitz, the parameter contribution is $O(\alpha)$, and the mass stays positive at that zero. The resulting compact stars have $2m<r$ throughout and admit the asymptotically flat Schwarzschild matching.

## 5. Fixing the number

Combine the integrals without discarding the inner contribution. With $\beta=\beta(h,d)$ from (9),
\[
 \begin{aligned}
 N&=h^{3/4}\left(n_T+\frac{\mathcal N}{\varepsilon A d^{1/4}}\right),\\
 N-M&=h^{7/4}\left(b_T+\frac{d^{3/4}}{\varepsilon A}\mathcal D\right).
 \end{aligned} \tag{12}
\]
Indeed the change of variables in Section 4 multiplies number by $(\varepsilon A d^{1/4})^{-1}$ and the normalized binding integral by $d$ times this factor. Set $d=h^3 C^{-4}w$. The number condition is precisely
\[
 w^{1/4}=\mathcal N/A+\varepsilon d^{1/4}n_T. \tag{13}
\]
On any compact positive $w$ interval, the right side is
\[
 N_o\,g(h)+o(1),\qquad
 g(h)=\frac{1-e^{-\ell(h)}}h,
\]
including $h\partial_h$ at fixed $w$ and $\partial_w$. This follows from (4), (8)–(11), since $1/A=(1-e^{-h\beta})/h$ has a smooth extension, and $h\partial_h$ at fixed $w$ equals $h\partial_h+3d\partial_d$ in the previous variables. The function $g$ extends to a positive $C^1$ function. Choose a compact positive interval containing all $[N_o g(h)]^4$ in its interior. Equation (13) now has exactly one root there by strict increase of the difference and opposite endpoint signs. It satisfies
\[
 w=[N_o g(h)]^4+o(1)
\]
including $h\,d/dh$ by implicit differentiation. Therefore $\beta=l(h)+o(1)$ including that derivative. Substituting in (12) gives (1).

In particular $d\kappa/dh=1+\ell'(h)+o(1)>0$. We check regularity of the number level in the original parameters. At fixed $(h,\beta)$ solve the ordinary initial-value problem from the inner edge, and use $v(T)=d$ to recover $d$ locally. The derivative in $d$ of $v(T)-d$ at fixed initial data is
\[
 -\frac{T}{d}v_x(T)-1=-1+O(\varepsilon^{1/3}).
\]
Indeed the numerator of the integrand in (6) stays bounded and $d\,T=\varepsilon^{-1/3}$. This local recovery agrees with the boundary-value solution by uniqueness of the initial-value problem. Thus for $\beta=\beta(h,d)$ the recovered coordinate is $d$ itself, so $\partial_d\beta\ne0$. This recovery only uses the segment $[1,T]$ and hence works for all $0<d<d_0$. At $d=d_0/2$ we have $\partial_d\beta=1+o(1)$ by (9). Consequently $\partial_d\beta>0$ throughout the segment of parameters by continuity. The Jacobian of $(\kappa,a)$ with respect to $(h,d)$ is $-h a(a-1)\partial_d\beta<0$. At fixed $h$ we have $N_d<0$ on the level. Indeed $N/N_*$ equals the right side of (13) divided by $w^{1/4}$ and $\partial_d w>0$. The Jacobian of $(\kappa,N)$ with respect to $(h,d)$ is $N_d\,d\kappa/dh<0$, where the total derivative follows the number level. Taking their ratio gives $N_a>0$. The graph is regular on the full positive depth interval $0<\kappa<\kappa(h_f)$. Its central argument is bounded away from zero as $\kappa\downarrow0$, because $\beta$ stays in a compact positive interval and
\[
 a(1-e^{-\kappa})=\frac{1-e^{-h(1+\beta)}}{1-e^{-h\beta}}.
\]
In particular $a\kappa>a(1-e^{-\kappa})>1$. The weak-field branch of Proposition 12.3 satisfies $a\kappa\to0$ and $N_a<0$. The uniqueness there is restricted to that asymptotic class. Conjecture 8.1 allows all regular graphs. The graph condition in the discussion of Lin–Wang (2.16) is $N_a\ne0$. Theorem 12.1 assumes an initial coercivity bound on the larger two-constraint space. We make no such assumption.

For fixed sufficiently large $C$, the graph and its binding fraction are real analytic at every interior $\kappa>0$. To verify this despite the change of formula at $z=1$, the inner moments are analytic for $u>0$. This follows by using the layer variable divided by its upper limit in Section 2. The only fractional endpoint powers are then fixed integrable weights. The remaining factors extend holomorphically in a small complex neighborhood of each positive parameter point. The central contraction extends to such a neighborhood by uniform convergence of analytic Picard iterates. Near the interface use $u=v-\beta$ as independent variable on a fixed small interval down to zero, with $dv/ds$ bounded away from zero. In the layer substitution the upper limit is $u$ times a positive analytic function. The scaled depth at the fraction $z\in[0,1]$ of that limit is $h^{-1}\log[1+(1-z)(e^{hu}-1)]$. This factors as $u(1-z)$ times a positive analytic function. Thus all fractional powers of $u$ are fixed functions of the independent variable. The equations are uniformly holomorphic in the other variables and parameters on sufficiently small complex neighborhoods for fixed $\varepsilon,\sigma,h>0$. Ordinary Picard iteration in this coordinate gives analytic edge data. The same argument near the surface uses $v$ as independent variable and (3), and between the two edges the coefficients are analytic. This proves analyticity of $N,M$ locally in the original parameters. Since $N_a\ne0$ the graph and its binding fraction are analytic there.

## 6. Ordering of the instability and the first strict maximum

By (W), the derivative of $[1-e^{-\ell(h)}]^4$ is positive on $(0,h_i]$, with a uniform positive lower bound after division by $h^3$. At $h_f$ it is strictly negative. From $B_c(0)>0$ there is a fixed $h_0\in(0,h_i)$ such that $(7/4)B_c+hB_c'$ has a positive lower bound on $[0,h_0]$. Therefore both terms of (1) have positive derivative on $(0,h_0]$ for sufficiently large $C$, including the errors. On $[h_0,h_f]$ the derivative of the first term is $O(\varepsilon/C)=o(C^{-4})$. It follows that $\widehat b$ increases strictly with positive derivative through $h_i$ and has negative derivative at $h_f$. All derivative signs transfer to the graph coordinate $\kappa$ because $d\kappa/dh>0$. Choose an interior $h_1<h_f$ sufficiently close to $h_f$ to retain the negative derivative. On the compact interval $[\kappa(h_i),\kappa(h_1)]$ the analytic derivative is nonzero at the endpoints. It has finitely many zeros, and at the first change from positive to negative the graph has a strict local maximum. No earlier strict maximum is possible, since the slope was positive up to $\kappa(h_i)$ and no earlier zero changed it to negative. Thus $\kappa(h_i)<\kappa_b<\kappa(h_1)<\kappa(h_f)$, and the graph extends through its first strict local maximum.

### Closed evolution and trial domain

Use exactly $X,Q,\mathcal B,H$ of Lin–Wang (8.4)–(8.6) and the maximal weak domain in (5.1)–(5.2). At every fixed star, $E_0=\sqrt{1-2M/R_{\rm surf}}<1$ by the surface matching of Proposition 2.4. The energy profile is continuous through the cutoff with zero trace, is $C^1$ on the occupied energy interval including its lower endpoint from the right, and has
\[
 q(E)=A_0 a\,\Phi'\big(a(1-E/E_0)\big)/E_0>0
\]
there. This is bounded at each star and bounded away from zero on every compact energy truncation. The distribution extended by zero has a continuous first derivative at the moving cutoff because $\Phi'(0)=0$. In particular the first parameter derivatives at fixed $(x,v)$ in Lin–Wang (2.11) belong to $X$ locally on the graph, since each equals $q$ times a bounded function. Each star admits a parameter neighborhood with a common compact support box by transversality. No such box uniform down to $\kappa=0$ is needed.

The metric is $C^2$. At the inner interface this follows from the $C^2$ profile and its moment integrals. At the surface the moments and their first radial derivatives vanish by (3). The central profiles are regular in $r^2$ by (2) and the regular central integral equation. Thus the Cartesian characteristic field $e^{-\lambda}(\nabla_v E,-\nabla_x E)$ is $C^1$. The sets $E\le E_0-\delta$ are compact and invariant, so the flow on the occupied interior is complete. These are the fixed-star hypotheses of Chapter 5 and Proposition B.1 of Lin–Wang. The moment correction in (5.2) is bounded and skew-adjoint by Cauchy–Schwarz and the uniform momentum bound at that star. Thus $\mathcal B$ is skew-adjoint on the free transport domain. Proposition 5.1 gives the closed group on $X$, with generator $\mathcal B\mathcal L$ on $D(\mathcal B)$, preserving $H$ and $Q$.

At $h_i$ choose a smooth radial function $F(r)$ identically one through the reference surface and on a neighborhood of it, and zero outside a larger fixed radius. Take it constant near zero. Put $\psi=q\,rw F$ and $g=\mathcal B\psi$. The quotient $\psi/q=(x\cdot v)F$ and its free transport derivative are bounded on the finite occupied region. Both are in $L^2_{\rm sph}(\Omega,q e^\lambda dx\,dv)$ and obey the weak derivative identity (5.1) by interior integration by parts. Equivalently, cutoffs in the invariant energy commute with free transport and give graph-norm convergence. Thus $\psi\in D(\mathcal B)$ and $g\in H$.

### Negative energy at the inner star

On the fixed support of $F$, the background converges to the reference one including its exterior mass and force. Indeed $h=h_i$ is fixed, $h\beta\to\ell(h_i)$, and on every bounded radial interval the integral equations converge to the reference equations with vacuum beyond the core edge. The law in layer variables has measure
\[
 d\beta_{\rm layer}=\big[2\varepsilon^2 a^2\xi+
                         aJ_\sigma'(a\xi-1)\big]\,d\xi,\qquad 0\le\xi\le1.
\]
It converges weakly to the unit atom at $\xi_*=1-e^{-\ell(h_i)}$ because $a$ has a finite limit greater than one. In Lin–Wang (11.11) the layer energy factor $e^y(1-\xi_*)$ tends to $e^{y_c}$, where $y_c$ is the reference intrinsic potential, and $e^{-y}$ tends to $e^{-\ell(h_i)}e^{-y_c}$. For clarity, the general integrand at a fixed radius is the reference expression with $1/e$ outside the parenthesis replaced by $e^{-y}$, and the following changes. Put $e_\xi=e^y(1-\xi)$, $u_\xi=\sqrt{(e_\xi^2-1)_+}$, and
\[
 A_F=F\int e_\xi u_\xi^3\,d\beta_{\rm layer},\quad Z_F=r^2 A_F/D.
\]
Use $V_\xi=u_\xi^2/e_\xi^2$ on active layers and set the inactive kernels to zero. Replace $T,W$ by $(V_\xi-\tau)F,V_\xi(Z_F-rF')$ and integrate the first term $3e_\xi^3u_\xi[\cdots]$ against the layer measure. The field term is $-(1+2\tau)Z_F A_F$. These formulas follow from $p_\psi=0$, $4\pi j_\psi=r e^{-\mu}A_F$ and Lin–Wang (11.9)–(11.10). The kinetic and flux kernels are continuous at a layer edge because of their vanishing momentum factors. Hence weak convergence and bounded convergence on the fixed radial interval give
\[
 \lim Q[g]/E_0=e^{-\ell(h_i)}\mathcal Q_w<0
\]
where $\mathcal Q_w$ is precisely the single-layer integral in (W). The derivative of $F$ is supported outside the reference layer and contributes zero in the limit. No distant halo contribution is lost, since the flux identity of Lin–Wang (5.3), $m_g=-4\pi r^2 e^{\mu-\lambda}j_\psi$, makes the field term vanish outside the support of $F$.

### From a negative test to a growing mode

For sufficiently large fixed $C$, the test vector $g\in H$ satisfies $Q[g]<0$. Theorem 5.2 of Lin–Wang counts growing radial modes by the negative index of $Q|_H$. Here only its existence implication is needed. In particular $Q[g]<0$ is asserted for the test vector. The growing eigenvector itself has zero energy by conservation.

For clarity, the relevant implication follows from the parity argument of that theorem. Write $\mathcal Fg=\sqrt{c_{\rm grav}}m_g$, $\mathcal K=\mathcal F^*\mathcal F$ and $\mathcal L=I-\mathcal K$ as in Lin–Wang (8.5). The field map is Hilbert–Schmidt because the squared kernel at radius $r$ integrates in phase space to at most $C r^{-2}\min(r^3,R_{\rm surf}^3)$ for a fixed star. By (5.3) and Cauchy–Schwarz,
\[
 \|\mathcal F\mathcal B z\|_2^2
 =16\pi^2\int_0^{R_{\rm surf}}r^2e^{3\mu+\lambda}(1+2r\mu')j_z^2\,dr
 \le C_{\rm star}\|z\|_X^2,\qquad
 j_z^2\le \int q w^2\,dv\int |z|^2/q\,dv.
\]
Thus $\mathcal F\mathcal B$ has a bounded extension $\mathcal J$ from $D(\mathcal B)$ to $X$. Duality gives $\mathcal K X\subset D(\mathcal B)$ and $\mathcal B\mathcal K=-\mathcal J^*\mathcal F$. Thus
\[
 \mathcal A=-\mathcal B\mathcal L\mathcal B
           =-\mathcal B^2-\mathcal J^*\mathcal J
\]
is self-adjoint on $D(\mathcal B^2)$ with closed form $Q[\mathcal B u]$ on $D(\mathcal B)$. Its negative index is nonzero by the trial $\psi$. It is finite since $\mathcal B$ injects every negative form subspace into a negative subspace of $I-\mathcal K$, with $\mathcal K$ compact. The negative spectral subspace therefore contains an eigenvector $u$ with eigenvalue $-\gamma^2<0$. By (5.1)–(5.2), momentum reversal preserves the domain and anticommutes with $\mathcal B$. Thus $\mathcal B$ exchanges the two parity sectors, and $\mathcal A$ preserves them. The field map kills odd functions, so $\mathcal A$ is nonnegative on the even sector and the negative eigenvector is odd. Consequently $\mathcal L u=u$ and
\[
 g_\gamma=u+\gamma^{-1}\mathcal B u\ne0,\qquad
 \mathcal B\mathcal Lg_\gamma=\gamma g_\gamma .
\]
Both summands are in the generator domain. The eigenvalue equation puts $g_\gamma$ in $\operatorname{Ran}\mathcal B\subset H$. Hence the group norm on $H$ is at least $e^{\gamma t}$ for $t>0$ at $\kappa(h_i)<\kappa_b$. This disproves Conjecture 8.1.
