# Finite phase crosscheck

Of 9,216 schedules, 96 give zero and 9,120 give positive rates. There are 311 distinct rates including zero, hence 310 positive rates. No positive pair gives 289/1296.

Counts in each paired column are **distinct ordered rate pairs / schedule realizations**. The last two columns count distinct values of U/(U+W).

| Case | All positive | Exact target | Closed band | As close or closer | Band shares | As close or closer shares |
|---|---:|---:|---:|---:|---:|---:|
| Common schedule | 310 / 9,120 | 0 / 0 | 0 / 0 | 0 / 0 | 0 | 0 |
| Fixed W = 784 | 310 / 9,120 | 0 / 0 | 0 / 0 | 0 / 0 | 0 | 0 |
| Independent | 96,100 / 83,174,400 | 0 / 0 | 35 / 24,448 | 7 / 4,608 | 35 | 7 |

## Method

Run `python3 -I -B crosscheck.py`.

Each exponent k runs from zero through order minus one, with orders (8,12,12,8). For X = exp(2πi/24), the phase exponents in X are j = (3k₁,2k₂,2k₃,3k₄). With weights h = (8,6,6,8), start with 200 and add (hᵢhₗ/2) times 4 cos((jᵢ−jₗ)π/12) for each i < l. Store each rate as the unique integer tuple (a,b,c,d) representing a + b√2 + c√3 + d√6.

For every schedule the script also multiplies the weighted polynomial by its conjugate using exponent differences modulo 24, then reduces by X⁸ = X⁴ − 1. It checks all eight coefficients against the tuple expanded using √2 = X + X³ − X⁵, √3 = 2X² − X⁶ and √6 = X + X³ + X⁵ − 2X⁷.

For a positive rate with frequency n, the common case counts n realizations on the diagonal. The fixed case counts n realizations for U with one all-identity W, even though four schedules give 784. Independent frequencies multiply.

To compare a share with p/q, take the sign of (q−p)U − pW. For A + B√3 with A,B in Q(√2), opposite signs give sign(A) times the sign of A² − 3B². Apply the same rule with √2 and integer coefficients. Equal signs and zero terms are direct. This uses integer arithmetic throughout. Both the target and the entire interval within |289/1296 − 0.22305| of 0.22305 lie in [22282/100000,22328/100000], so filtering that closed band first loses no hits. Two shares coincide exactly when UW′ = U′W, tested by tuple multiplication.

## Reachable controls

A common positive schedule gives 1/2. With W fixed, U exponents (0,6,6,0) give 16 and share 1/50, attained by four U schedules. Independently, U exponents (0,0,3,6) and W exponents (0,1,11,0) give 200/(564 + 192√3), a band hit within the distance cutoff.

## All distinct band shares

Each row specifies U/(U+W) in the tuple notation above. The last column includes equality at the distance cutoff.

| U | W | As close or closer |
|---|---|---|
| (200, 0, 0, 0) | (364, 0, 192, 0) | yes |
| (36, 0, 0, 0) | (80, 32, 0, 0) | no |
| (128, 64, 0, 0) | (328, 96, 36, 96) | yes |
| (92, 0, 48, 0) | (236, 64, 96, 48) | no |
| (104, 0, 0, 0) | (164, 40, 48, 24) | no |
| (104, -40, 12, -24) | (116, 0, -48, 0) | no |
| (104, -8, 12, 24) | (328, 192, 0, 0) | no |
| (152, -64, 12, 0) | (236, 136, -48, -24) | no |
| (200, 0, -96, 0) | (248, -112, 84, -48) | no |
| (248, 64, -84, 0) | (400, 192, 0, 0) | no |
| (248, -64, -84, 0) | (152, 64, -48, -48) | yes |
| (248, 112, -84, -48) | (400, -96, 0, 96) | yes |
| (260, -112, 0, 0) | (236, 0, 0, 48) | no |
| (236, -136, -48, 24) | (296, 0, -132, 0) | no |
| (104, 32, 0, 0) | (520, 0, 0, 0) | yes |
| (104, -32, 0, 0) | (328, -48, 36, -48) | no |
| (232, 0, -36, 0) | (424, 0, 96, 0) | no |
| (152, -8, -36, 24) | (292, 48, 0, 48) | no |
| (92, -8, 0, 24) | (424, 0, 36, 0) | no |
| (68, 16, 0, 0) | (328, -48, -36, 48) | no |
| (272, -112, -96, 48) | (152, -16, -12, 48) | no |
| (272, 16, -96, -48) | (128, -64, 0, 0) | no |
| (104, 8, -12, 24) | (368, 0, 96, 0) | no |
| (104, -8, -12, -24) | (272, -160, 0, 0) | no |
| (200, 96, -36, -48) | (272, 192, 0, 0) | no |
| (200, -48, -36, 48) | (652, 0, 0, 0) | no |
| (200, -48, -36, 48) | (424, 0, 132, 0) | yes |
| (328, -96, 0, 0) | (248, 112, 84, 48) | yes |
| (292, -96, 0, 0) | (272, 192, 0, 0) | no |
| (328, -144, -36, 48) | (296, 88, 84, 24) | no |
| (272, 0, 0, -96) | (400, -192, 0, 0) | no |
| (328, -48, 36, -48) | (272, 112, 96, 48) | no |
| (328, 0, 0, -96) | (248, 112, -48, 0) | no |
| (328, 96, -36, -96) | (272, 16, 96, 48) | no |
| (400, -192, 0, 0) | (200, 48, 36, 48) | no |
