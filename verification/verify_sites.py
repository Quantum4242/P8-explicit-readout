"""Independent site-basis proof. Requires SymPy. Run with ordinary Python."""
from math import factorial
from sympy import Matrix, Rational, eye, ones, zeros

HALF_STEPS = (2, 4, 5, 7, 9, 13, 15, 17, 20, 22, 24, 26, 28, 31, 32, 36, 39)
N = 8


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def observable_space(K):
    """Close the even commutator Krylov space before projecting onto diagonals."""
    projectors = [eye(N)[:, j] * eye(N)[j, :] for j in range(N)]
    full, diagonals = [], []
    for _ in range(18):
        full.append(Matrix([v for x in projectors for v in x]))
        diagonals.append(Matrix([x[i, i] for x in projectors for i in range(N)]))
        for _ in range(2):
            projectors = [K*x - x*K for x in projectors]
    C = Matrix.hstack(*diagonals[:17])
    rows = C.T.rref()[1]
    require(len(rows) == 17, "projected basis has unexpected dimension")
    require(Matrix.hstack(*full).rank() == 17, "failure of invariant closure")
    require(C.row_join(ones(64, 1)/8).rank() == 17, "target outside image")
    return rows


def approximate_transition_columns(K, rows):
    """Rational approximants and uniform entry error for the true site probabilities."""
    degree = 240
    scale = 2**100
    denominator = 2**degree * factorial(degree)
    powers = []
    power = eye(N)
    for _ in range(degree + 1):
        powers.append([int(power[i % N, i // N]) for i in rows])
        power = power*K
    # ||K||_2 <= 2 and exp(sK) is orthogonal for real s. Integral remainder.
    remainder = Rational(39**(degree+1), factorial(degree+1))
    amplitude_error = remainder + Rational(1, scale)
    columns = []
    for m in HALF_STEPS:
        numerators = [0]*len(rows)
        coeff = denominator
        for k, entries in enumerate(powers):
            numerators = [v + coeff*entry for v, entry in zip(numerators, entries)]
            if k < degree:
                coeff, residual = divmod(coeff*m, 2*(k+1))
                require(residual == 0, "unexpected nonintegral coefficient")
        amplitudes = [Rational((v*scale)//denominator, scale) for v in numerators]
        columns.append(Matrix([a*a for a in amplitudes]))
    return Matrix.hstack(*columns), amplitude_error*(2+amplitude_error)


def main():
    K = zeros(N)
    for i in range(N-1):
        K[i, i+1], K[i+1, i] = 1, -1
    rows = observable_space(K)
    B0, eps = approximate_transition_columns(K, rows)
    inverse = B0.inv()
    norm = max(sum(abs(x) for x in inverse.row(i)) for i in range(len(rows)))
    q = norm*len(rows)*eps
    require(q < 1, "inverse perturbation too large")
    weights = inverse*ones(len(rows), 1)/8
    radius = q*max(abs(w) for w in weights)/(1-q)
    require(radius < Rational(1, 10**24), "wide enclosure")
    require(min(weights)-radius > Rational(27, 1000), "weight too small")
    print("PASS: invariant-space dimension = 17; uniform 64-vector is in its image.")
    print("Selected site rows (flattened, zero based):", rows)
    print("PASS: inverse perturbation norm < 1; every exact weight > 27/1000.")
    print("PASS: individual errors in the rational approximate solve < 1e-24.")
    print("All 64 exact constraints follow. Normalization follows from column sums.")
    print("Time and midpoint display (rounded):")
    for m,w in zip(HALF_STEPS, weights):
        print(f"{m/2:4.1f}  {float(w):.12f}")


if __name__ == "__main__":
    main()
