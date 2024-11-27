# `z e t a n a t e`

Zetanator numerically lists the positive heights of [zeros](https://en.wikipedia.org/wiki/Zero_of_a_function) of the [Riemann zeta function](https://en.wikipedia.org/wiki/Riemann_zeta_function) on the [critical line](https://en.wikipedia.org/wiki/Riemann_hypothesis#Zeros_on_the_critical_line).

To install and run it, enter these commands in your computer's terminal:

1. `git --version` to confirm that [Git](https://git-scm.com/install/) is installed, and `cl` to confirm that [the C compiler](https://learn.microsoft.com/en-us/cpp/build/reference/compiling-a-c-cpp-program) is available on Windows or `cc --version` and `make --version` to confirm that [GNU Compiler Collection](https://gcc.gnu.org/install/) and [GNU Make](https://www.gnu.org/software/make/#download) are installed on MacOS or Linux. On Windows, use the [x64 Native Tools Command Prompt](https://learn.microsoft.com/en-us/cpp/build/building-on-the-command-line#developer-command-prompt-shortcuts) from [Microsoft C++ Build Tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/) with the [Desktop development with C++ workload](https://learn.microsoft.com/en-us/cpp/build/vscpp-step-0-installation) installed.
2. `git clone https://github.com/Zushah/Zetanator.git` to download the Zetanator code.
3. `cd Zetanator` to enter the code folder.
4. `cl /O2 /fp:precise /GL /MT /std:c11 zetanator.c /link /LTCG /out:zetanate.exe` to build on Windows or `make` to build on MacOS or Linux.
5. `./zetanate 10` to print the first ten positive critical-line zeros.
6. `./zetanate 1000000 > zeros.txt` to save the first million zeros in `zeros.txt`.
7. `./zetanate 90000000 100000000 > zeros.txt` to save zeros 90,000,001 through 100,000,000 in `zeros.txt`.

Zetanator is available under the [Mozilla Public License 2.0](https://github.com/Zushah/Zetanator/blob/main/LICENSE.md).

Zetanator has been benchmarked using the executable's timer on Ubuntu 24.04 via [WSL2 6.18.58.1](https://github.com/microsoft/WSL2-Linux-Kernel/tree/linux-msft-wsl-6.18.58.1) on Windows 11 with an [Intel Core i5-14400F](https://www.intel.com/content/www/us/en/products/sku/236777/intel-core-i5-processor-14400f-20m-cache-up-to-4-70-ghz/specifications.html) and GCC 13.3.0. Every row is one direct run with standard output redirected to `/dev/null` so terminal rendering is excluded. Note that WSL host scheduling causes noticeable variation, especially on longer runs.

| Command | Zeros | Time | Zeros per second |
|---|---:|---:|---:|
| `./zetanate 1000 > /dev/null` | 1,000 | 0.00150531 seconds | 664,316 |
| `./zetanate 5000 > /dev/null` | 5,000 | 0.00407320 seconds | 1,227,535 |
| `./zetanate 10000 > /dev/null` | 10,000 | 0.00673878 seconds | 1,483,949 |
| `./zetanate 50000 > /dev/null` | 50,000 | 0.01825658 seconds | 2,738,738 |
| `./zetanate 100000 > /dev/null` | 100,000 | 0.03230646 seconds | 3,095,356 |
| `./zetanate 500000 > /dev/null` | 500,000 | 0.14951620 seconds | 3,344,119 |
| `./zetanate 1000000 > /dev/null` | 1,000,000 | 0.33429275 seconds | 2,991,390 |
| `./zetanate 5000000 > /dev/null` | 5,000,000 | 2.62355632 seconds | 1,905,810 |
| `./zetanate 10000000 > /dev/null` | 10,000,000 | 6.74067740 seconds | 1,483,530 |
| `./zetanate 50000000 > /dev/null` | 50,000,000 | 74.24809461 seconds | 673,418 |
| `./zetanate 100000000 > /dev/null` | 100,000,000 | 210.58367857 seconds | 474,871 |
| `./zetanate 500000000 > /dev/null` | 500,000,000 | 2983.80784759 seconds | 167,571 |

Zetanator essentially works by turning the search for special [zeros](https://en.wikipedia.org/wiki/Zero_of_a_function) into a search for places where a wavy curve crosses a horizontal line. Imagine checking whether the curve is above or below that line at a sequence of landmarks. If it is above at one point and below at the next, it must cross somewhere between them. Zetanator then looks more closely between those points to narrow down the crossing. Some stretches hide several crossings close together, so it checks those stretches more carefully and keeps track of how many crossings it expects to find. A mathematical shortcut lets it calculate the curve using a finite sum of waves with a small correction, and the positions of the crossings give the zero heights it prints.

To make this picture precise, the curve must first be related to the function whose zeros are sought. The [Riemann zeta function](https://en.wikipedia.org/wiki/Riemann_zeta_function) connects an [infinite series](https://en.wikipedia.org/wiki/Series_%28mathematics%29) familiar from [calculus](https://en.wikipedia.org/wiki/Calculus) with the distribution of [prime numbers](https://en.wikipedia.org/wiki/Prime_number). For a [complex variable](https://en.wikipedia.org/wiki/Complex_number) $`s = \sigma + it`$, where $`i^2 = -1`$, its defining series is:

```math
\zeta(s) = \sum_{n=1}^{\infty} n^{-s}, \qquad \sigma > 1.
```

Here $`n^{-s} = e^{-s \log n}`$, so each term has absolute value $`n^{-\sigma}`$. The [convergence](https://en.wikipedia.org/wiki/Convergent_series) of the real [$`p`$-series](https://en.wikipedia.org/wiki/Harmonic_series_%28mathematics%29#P-series) therefore gives [absolute convergence](https://en.wikipedia.org/wiki/Absolute_convergence) when $`\sigma > 1`$. [Unique factorization into primes](https://en.wikipedia.org/wiki/Fundamental_theorem_of_arithmetic) then yields [Euler's product](https://en.wikipedia.org/wiki/Euler_product):

```math
\zeta(s) = \prod_{p\text{ prime}} \left( 1 - p^{-s} \right)^{-1}.
```

Expanding each factor as a [geometric series](https://en.wikipedia.org/wiki/Geometric_series) produces every positive integer exactly once. Absolute convergence justifies this rearrangement and shows that the product is nonzero in this region. These series and product representations provide the starting point for studying the function beyond the domain of its defining series.

To reach that larger domain, one uses [analytic continuation](https://en.wikipedia.org/wiki/Analytic_continuation), which extends a [complex differentiable function](https://en.wikipedia.org/wiki/Holomorphic_function) while preserving its values wherever the original definition applies. The zeta function has a unique such continuation to the [complex plane](https://en.wikipedia.org/wiki/Complex_plane) apart from a [simple pole](https://en.wikipedia.org/wiki/Pole_%28complex_analysis%29) at $`s = 1`$. A simple pole means that its singular part is a constant multiple of $`1 / (s - 1)`$. In this case that constant is one. The continued function can have zeros even though the original series and product do not vanish where they converge absolutely.

The symmetry of these zeros is expressed by the [Riemann xi function](https://en.wikipedia.org/wiki/Riemann_xi_function):

```math
\xi(s) = \frac12 s (s-1) \pi^{-s/2} \Gamma\! \left( \frac{s}{2} \right) \zeta(s), \qquad \xi(s) = \xi(1 - s).
```

The [gamma function](https://en.wikipedia.org/wiki/Gamma_function) extends the [factorial operation](https://en.wikipedia.org/wiki/Factorial), with $`\Gamma(n) = (n - 1)!`$ for positive integers $`n`$. The apparent [singularities](https://en.wikipedia.org/wiki/Singularity_%28mathematics%29) in this expression cancel, leaving $`\xi`$ complex differentiable everywhere. The [functional equation](https://en.wikipedia.org/wiki/Riemann_zeta_function#Riemann%27s_functional_equation) leads to the [trivial zeros](https://en.wikipedia.org/wiki/Riemann_zeta_function#Zeros_of_the_Riemann_zeta_function) of $`\zeta`$ at the negative even integers. All remaining zeros lie in the [critical strip](https://en.wikipedia.org/wiki/Riemann_zeta_function#Zeros,_the_critical_line,_and_the_Riemann_hypothesis) $`0<\mathrm{Re}(s) < 1`$. [Conjugation](https://en.wikipedia.org/wiki/Complex_conjugate) gives an additional symmetry, $`\zeta(\overline{s})=\overline{\zeta(s)}`$. Consequently, a [nontrivial zero](https://en.wikipedia.org/wiki/Riemann_zeta_function#Zeros,_the_critical_line,_and_the_Riemann_hypothesis) $`\rho`$ is accompanied by $`1-\rho`$, $`\overline{\rho}`$, and $`1 - \overline{\rho}`$, with some of these points coinciding when $`\mathrm{Re}(\rho) = 1/2`$.

The [Riemann hypothesis](https://en.wikipedia.org/wiki/Riemann_hypothesis) asserts that every nontrivial zero lies on the [critical line](https://en.wikipedia.org/wiki/Riemann_hypothesis#Zeros_on_the_critical_line) $`\mathrm{Re}(s)=1/2`$. The numerical problem considered here is to find positive heights $`\gamma`$ satisfying:

```math
\zeta\! \left( \frac12 + i \gamma \right) = 0.
```

The first three heights are approximately $`14.13472514`$, $`21.02203964`$, and $`25.01085758`$. Their negatives give the [conjugate zeros](https://en.wikipedia.org/wiki/Complex_conjugate) below the [real axis](https://en.wikipedia.org/wiki/Complex_plane). Searching the critical line does not assume that every zero lies there, but it also cannot reveal a zero elsewhere in the strip.

Although the zeta function takes [complex values](https://en.wikipedia.org/wiki/Complex_number), its zeros on this line can be found through a [real function](https://en.wikipedia.org/wiki/Real-valued_function). Define the [Riemann–Siegel angle](https://en.wikipedia.org/wiki/Riemann%E2%80%93Siegel_theta_function) by:

```math
\theta(t) = \mathrm{Im} \log \Gamma\! \left( \frac14 + \frac{it}{2} \right) - \frac{t}{2} \log \pi,
```

where the [logarithm](https://en.wikipedia.org/wiki/Complex_logarithm) is chosen continuously from $`t=0`$ with $`\theta(0) = 0`$. This choice follows the angle continuously rather than resetting it after each full revolution. The functional equation implies that the [Hardy Z function](https://en.wikipedia.org/wiki/Z_function):

```math
Z(t) = e^{i\theta(t)} \zeta\! \left( \frac12 + it \right)
```

is real for real $`t`$. Since the exponential factor never vanishes, the real zeros of $`Z`$ correspond exactly to the zeros of $`\zeta`$ on the critical line. The [intermediate value theorem](https://en.wikipedia.org/wiki/Intermediate_value_theorem) is directly useful, as opposite signs at the endpoints of an interval guarantee at least one zero inside it, although they do not guarantee that the interval contains only one zero.

For positive heights in the range of interest, the angle is efficiently approximated by its large-$`t`$ expansion:

```math
\theta(t) \sim \frac{t}{2} \log\! \left( \frac{t}{2\pi} \right) - \frac{t}{2} - \frac{\pi}{8} + \frac{1}{48t} + \frac{7}{5760t^3} + \frac{31}{80640t^5} + \cdots.
```

An [asymptotic expansion](https://en.wikipedia.org/wiki/Asymptotic_expansion) describes the error after a fixed number of terms as the variable grows. It does not need to converge when indefinitely many terms are added at a fixed argument. The approximation used here retains the inverse powers through $`t^{-11}`$. The leading [derivative](https://en.wikipedia.org/wiki/Derivative) is $`\theta'(t) \approx \tfrac12\log(t/(2\pi))`$, which describes how rapidly the [phase](https://en.wikipedia.org/wiki/Phase_%28waves%29) turns at large heights.

Evaluating $`Z(t)`$ by its original infinite series is not possible on the critical line, where that series does not converge. The [Riemann–Siegel formula](https://en.wikipedia.org/wiki/Riemann%E2%80%93Siegel_formula) instead gives a finite oscillating sum and a correction. Let:

```math
\tau = \frac{t}{2\pi}, \qquad m = \left\lfloor \sqrt{\tau} \right\rfloor, \qquad p = \sqrt{\tau} - m.
```

The [floor symbol](https://en.wikipedia.org/wiki/Floor_and_ceiling_functions) denotes the greatest integer no larger than its argument, so $`0 \le p < 1`$. Then:

```math
Z(t) = 2 \sum_{n = 1}^{m} \frac{\cos\! \left( \theta(t) - t\log n \right)}{\sqrt n} + R(t).
```

The correction has an asymptotic expansion of the form:

```math
R(t) \sim (-1)^{m - 1} \tau^{-1/4} \sum_{j = 0}^{\infty} C_j(p) \tau^{-j/2}.
```

The [smooth functions](https://en.wikipedia.org/wiki/Smoothness) $`C_j`$ account for the part omitted by the finite sum. Each successive term introduces another factor of $`\tau^{-1/2}`$, so fewer correction terms are needed at larger heights for a given numerical accuracy. The present calculation retains nine terms when $`\tau \le 256`$, six when $`256 < \tau \le 10000`$, and four above that range.

These coefficient functions are approximated by [Chebyshev polynomials](https://en.wikipedia.org/wiki/Chebyshev_polynomials) after [changing variables](https://en.wikipedia.org/wiki/Change_of_variables) to $`x = 2p - 1`$, which lies in $`[-1, 1]`$. The polynomials are characterized by:

```math
T_k(\cos u) = \cos(ku), \qquad T_0(x)=1, \qquad T_1(x) = x, \qquad T_{k+1}(x) = 2x T_k(x) - T_{k-1}(x).
```

This [recurrence](https://en.wikipedia.org/wiki/Recurrence_relation) evaluates the polynomials using only multiplication and addition. Their bounded oscillation on $`[-1, 1]`$ makes them useful for approximating smooth functions across an interval. Each $`C_j`$ is represented here by twelve coefficients, using [polynomial degrees](https://en.wikipedia.org/wiki/Degree_of_a_polynomial) that are even for even $`j`$ and odd for odd $`j`$. This respects the symmetry of the correction about $`p = 1/2`$.

To organize the search, it is useful to estimate how many zeros lie below a given height. If $`N(T)`$ counts the nontrivial zeros with $`0 < \mathrm{Im}(s) \le T`$, including [multiplicities](https://en.wikipedia.org/wiki/Multiplicity_%28mathematics%29), then the [Riemann-von Mangoldt formula](https://en.wikipedia.org/wiki/Riemann%E2%80%93von_Mangoldt_formula) gives:

```math
N(T) = \frac{T}{2\pi} \log\! \left( \frac{T}{2\pi} \right) - \frac{T}{2\pi} + O(\log T).
```

The final term uses [big O notation](https://en.wikipedia.org/wiki/Big_O_notation), meaning that the difference from the displayed main expression is bounded in magnitude by a constant times $`\log T`$ for sufficiently large $`T`$. This count concerns the whole critical strip. Differentiating its smooth main term suggests a mean spacing of $`2\pi / \log(T/(2\pi))`$ between successive zero heights. Individual gaps can differ substantially from this average. Inverting the leading count gives the height estimate $`T \sim 2\pi k/\log k`$ for the $`k`$-th zero of the strip, which also supplies an initial scale for the numerical search.

The phase provides a more precise set of landmarks through the [Gram points](https://en.wikipedia.org/wiki/Riemann%E2%80%93Siegel_theta_function#Gram_points) $`g_n`$, defined in the increasing part of $`\theta`$ by:

```math
\theta(g_n) = n\pi.
```

They are computed by [Newton's method](https://en.wikipedia.org/wiki/Newton%27s_method) applied to this equation:

```math
t_{r+1} = t_r - \frac{\theta(t_r) - n\pi}{\theta'(t_r)},
```

using the asymptotic approximations for the angle and its derivative. Adjacent Gram points differ in phase by $`\pi`$, so their spacing follows the same leading estimate as the mean zero spacing. A Gram point is called good when $`(-1)^n Z(g_n) > 0`$. Two adjacent good Gram points have opposite signs of $`Z`$ and therefore enclose at least one zero. The frequent occurrence of one zero in each [Gram interval](https://en.wikipedia.org/wiki/Riemann%E2%80%93Siegel_theta_function#Gram_points) is known as [Gram's law](https://en.wikipedia.org/wiki/Riemann%E2%80%93Siegel_theta_function#Gram_points), but it is not a universal rule.

When the expected sign pattern fails, several Gram intervals can be considered together. A [Gram block](https://en.wikipedia.org/wiki/Riemann%E2%80%93Siegel_theta_function#Gram_points) has good endpoints and no good Gram point in its interior. A block from $`g_a`$ to $`g_b`$ has an expected count of $`b - a`$ zeros. This expectation guides subdivision into smaller intervals whose endpoint signs differ. It is not itself a proof of the count. Even an interval with opposite endpoint signs can contain three zeros, since the sign changes three times before reaching the other endpoint.

Therefore, the search uses a table of known exceptional intervals within its supported range, where an ordinary single-interval search would miss additional zeros. It tracks any excess over the expected count when processing subsequent blocks. The extra zeros of an exception can also lie before the block that lacks them, so the zeros of the last few blocks receive their indices only after later blocks have been checked. A deficit that extending a block does not resolve is searched again together with those earlier blocks, which does not depend on the table being complete. For a requested range that starts after the first zero, it also examines consecutive blocks on both sides of a nearby starting point and checks their numerical counts before assigning indices. These checks allow the computation to begin near the requested heights rather than enumerate every preceding zero. Every run (except for a run stopped early with `Ctrl+C`) also makes this check near its last requested zero and stops with an error if the certified count disagrees with the number of zeros found. The success of all these checks still depends on resolving the relevant sign changes accurately.

Once a sign-changing interval has been isolated, its zero is refined by combining [bisection](https://en.wikipedia.org/wiki/Bisection_method) with [secant](https://en.wikipedia.org/wiki/Secant_method) and [inverse quadratic interpolation](https://en.wikipedia.org/wiki/Inverse_quadratic_interpolation). Bisection preserves a bracket while interpolation uses the sampled values to estimate a better position. Near a [simple zero](https://en.wikipedia.org/wiki/Multiplicity_%28mathematics%29#Multiplicity_of_a_root_of_a_polynomial) $`\gamma`$, the [local approximation](https://en.wikipedia.org/wiki/Linear_approximation):

```math
Z(t) \approx Z'(\gamma)(t-\gamma)
```

explains why function accuracy matters as well as interval width. A [numerical error](https://en.wikipedia.org/wiki/Numerical_error) of size $`\varepsilon`$ in the function value can cause a height error of roughly $`\varepsilon / |Z'(\gamma)|`$. A small derivative therefore makes a zero more sensitive to evaluation error. At large heights, forming the phase $`\theta(t) - t\log n`$ also requires care because [subtraction can lose significant digits](https://en.wikipedia.org/wiki/Catastrophic_cancellation). Compensated phase calculations and, for selected close zeros, [extended precision](https://en.wikipedia.org/wiki/Extended_precision) reduce these errors. An additional [Newton correction](https://en.wikipedia.org/wiki/Newton%27s_method) is used where appropriate to improve the final height.

The resulting heights are printed to six decimal places, with supported ending indices through $`500{,}000{,}000`$. These are numerical approximations, rather than [interval bounds](https://en.wikipedia.org/wiki/Interval_arithmetic) that prove the last printed digit. A sign-change search can also miss zeros of even multiplicity, which touch zero without crossing it. The distinction between locating zeros and proving a complete count is therefore essential. When the count check near the end of a run succeeds, it is numerical evidence that the list is complete up to that point, and that the zeros of the critical strip at those heights are simple and lie on the critical line. It falls short of a proof because the signs it relies on come from floating-point values, not interval arithmetic. Therefore, the calculation of Zetanator provides numerical evidence about the critical line of the [Riemann zeta function](https://en.wikipedia.org/wiki/Riemann_zeta_function), while a proof of the [Riemann hypothesis](https://en.wikipedia.org/wiki/Riemann_hypothesis) would have to account for every nontrivial zero at every height.
