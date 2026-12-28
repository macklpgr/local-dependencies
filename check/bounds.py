"""Exact arithmetic for the numerical bounds in the paper. Run without -O."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable Python assertions.")
u = F(73, 100)
assert F(4, 5)**7 * F(3, 5)**3 > u**10
assert F(54, 100) > u**2
# At l/b = 10/3 the tilted expectation before the two omissions is 25b/27.
assert (F(10, 3) - 1)/9 + F(2, 3) == F(25, 27)
assert F(4, 3) > F(25, 27)
assert F(2, 243) >= F(1, 122)
assert F(1, 5) >= u / 122
# For n>=3, 1/(n+1)! <= (1/4)/n!, so e <= 1+1+1/2+(1/6)/(1-1/4).
assert 2 + F(1, 2) + F(1, 6)/(1-F(1, 4)) < F(11, 4)
assert 122 * F(11, 4)**3 / u < 4000
assert 2 * u**2 * F(969, 1000)**2 > 1
assert 4000 * 1502**3 < F(1021, 1000)**1500
assert F(21, 1021) > F(3, 1502)
assert F(969, 1000) * F(1021, 1000) < F(99, 100)
assert 4 * F(99, 100)**1500 * (150000 + 9900) < F(1, 5)
print("All rational checks passed for the cutoff c >= 1500r.")

