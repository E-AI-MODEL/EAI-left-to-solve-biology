# Uniform adjacent K = 1 NK model: exact Bernstein iteration

This candidate treats only the uniform K = 1 warm-up of
https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant .
It brackets the Durrett--Limic probability growth constant lambda, not the
expected-count base 2*lambda, between consecutive multiples of 10^-300.
The width is exactly 10^-300. No Gaussian or uniform K = 2 bound is claimed.
The result is a mathematical statement about this random model, not an
empirical biological conclusion.

## Prior work and credit

Durrett and Limic, *Rigorous results for the NK model*, Ann. Probab. 31
(2003), https://sites.math.duke.edu/~rtd/reprints/paper127.pdf , provide
the symmetric integral operator used here. The problem brief identifies
polynomial Collatz--Wielandt bounds as an accepted method. Earlier
project work includes #22 (andreasfp96-stack), #226 (purplefaucet), and
@lucasfreund2-cmd's candidate #3994 at
bf7be20d4f45554bf8b45c2ab3d04dff04e18114, whose exact interval has width
10^-200. Our independently derived Bernstein-coordinate recurrence uses
no truncated power iterations, floating-point proposals, or high-degree
monomial-to-Bernstein conversion. The output interval was checked by
exact rational comparison to lie strictly inside #3994's interval.
The earlier candidates have not been treated as accepted results.

## Derivation of the exact integer recurrence

Write B[k,d](x) = binom(d,k) x^k (1-x)^(d-k), and let

    p(x) = sum_{k=0}^d c[k] B[k,d](x).

The symmetric kernel on [0,1]^2 is

    K(x,y) = (x+y)^2/2 - max(x+y-1,0)^2.

It is continuous, nonnegative, and is the CDF of the sum of two
independent U[0,1] variables evaluated at x+y. Let T be its integral
operator. Splitting the integral at y=1-x gives

    (Tp)'''(x) = -2 p(1-x),  0 < x < 1,
    (Tp)(0)   = integral_0^1 y^2 p(y) dy / 2,
    (Tp)'(0)  = integral_0^1 y p(y) dy,
    (Tp)''(0) = integral_0^1 p(y) dy.

These identities extend by polynomial equality to both endpoints, so Tp
is a polynomial of degree at most d+3. The elementary beta integrals of
B[k,d], y B[k,d], and y^2 B[k,d] are respectively

    1/(d+1), (k+1)/((d+1)(d+2)),
    (k+1)(k+2)/((d+1)(d+2)(d+3)).

Set D=(d+1)(d+2)(d+3). The Bernstein coefficients q of 2D Tp at
formal degree d+3 satisfy

    q[0] = sum (k+1)(k+2)c[k],
    q[1] = q[0] + 2 sum (k+1)c[k],
    q[2] = 2 q[1] - q[0] + 2 sum c[k],
    q[j+3] = 3 q[j+2] - 3 q[j+1] + q[j] - 4 c[d-j]
              for 0 <= j <= d.

Indeed, the derivative of a Bernstein polynomial of degree m is m
times the first forward differences at degree m-1. Thus the third
forward differences of q equal -4 times the reflected vector c, by
the third-derivative identity and B[k,d](1-x)=B[d-k,d](x). The three
initial coefficients follow from the three beta integrals above.
The initial coefficients and all the differences uniquely determine q.

Elevating a degree-m vector c to degree m+1, the vector with entries
(m+1-j)c[j] + j c[j-1] (out-of-range terms zero) represents (m+1)p.
Three elevations therefore yield an integer vector e representing D p
at degree d+3. No change of basis or rounding is needed. The image
recurrence and elevation each require O(d) integer operations, excluding
the cost of the growing integers. Common positive factors are removed
by gcd after each iteration. Consequently 400 iterations from p=1
produce an exactly represented positive trial polynomial of degree 1200.

## Proof of both endpoints

The Bernstein basis is nonnegative and sums to 1. The script checks
all trial and elevated coefficients are strictly positive. For rational
l and u it verifies, by exact integer comparisons, all coefficients of
q-2 l e and 2 u e-q are nonnegative. It follows at every x in [0,1] that

    0 < p(x),   l p(x) <= (Tp)(x) <= u p(x).

The lower bound follows from the Rayleigh variational principle for
the compact self-adjoint operator T: integrating p Tp >= l p^2 gives
lambda >= l. For the upper bound, let f be any eigenfunction with
nonzero eigenvalue alpha. It has a continuous representative because
K is continuous, so M = max |f(x)|/p(x) is finite and positive.
Positivity of K gives |Tf| <= T|f| <= M Tp <= M u p. At a maximizer of
|f|/p, this implies |alpha| <= u. The largest eigenvalue lambda is
therefore <= u. This proves enclosure for the exact operator on the
whole interval, not a discretized matrix. No convergence rate of
power iteration is assumed; the final verified inequalities suffice.

The code computes exact floor and ceiling ratios for all coefficients
q[k]/(2 e[k]), rounds outward on the 10^-300 grid and checks that the
resulting endpoints are adjacent. It repeats the endpoint comparisons.
There is no floating-point arithmetic, discretization error, or
unbounded numerical tail in the certificate. No external data or
nonstandard Python dependencies are required.

## Separate exact Rayleigh quotient

To meet the explicit lower-bound certificate in the problem contract, the
script also evaluates the exact Rayleigh quotient for the degree-600 trial
after 200 power iterations. With q and e at degree m=d+3, let A_i=c_i
binom(d,i), B_j=q_j binom(m,j), and Z_j=e_j binom(m,j). Their convolutions
are the unscaled Bernstein product coefficients. For N=d+m, integration
of x^k(1-x)^(N-k) is k!(N-k)!/(N+1)!. Hence the quotient is exactly

    sum_k (A*B)_k k!(N-k)! / (2 sum_k (A*Z)_k k!(N-k)!).

The common factor (N+1)! cancels, as does D. The convolution uses integer
packing: the slot width exceeds the maximum possible coefficient bit
length (maximum operand bit lengths plus the bit length of the maximum
number of terms per coefficient). Thus ordinary integer multiplication
recovers each coefficient without carries between slots. The program
checks the resulting quotient against the claimed lower endpoint by
cross multiplication. Three extra oracles check convolution and the
known exact quotients for p=1 (1/2) and p=1+x (39/70). This additional
certificate uses no new approximations and leaves both endpoints intact.

## Reproduction and limits

Run `python3 -I run.py` in a networkless environment. The last line is
JSON containing the two rational decimal strings from claim.json.
Local execution is timed separately; the original pointwise-only version
ran in 2.05 seconds and 104716 KiB maximum RSS. The additional exact
Rayleigh computation is included in this version. Neither is a measurement
of the official biology sandbox. The verifier also performs 70 direct
exact integration comparisons against a separate monomial-integration
implementation, 70 degree-elevation comparisons, and two negative
controls which move endpoints inward by one last-place unit. These are
implementation self-tests, not an independent reviewer sign-off.

The result uses the published identification of the uniform K=1 growth
constant with the top eigenvalue of T. It neither settles K=2 nor the
Gaussian case, and does not assert a biological leaderboard award.

Author: E-AI-MODEL. AI assistance: ChatGPT, GPT-6.2. The derivation and
implementation were developed for this candidate; no external solver or
code from another submission is imported. Independent review requested;
no VERIFIED sign-off or upstream PR is claimed here.
