# Shared signs with both rates positive

Every orbit retains at least eight of the sixteen patterns. Either the two
rates agree everywhere, or the retained center share takes values **strictly
on both sides of 1/2**. Thus the only constant is 1/2 (attained by identical
schedules), and no orbit stays in [0.22282, 0.22328].

This assumes the stated common sign action on the four terms with weights
(8,6,6,8) on each line. On a path any edge signs can be realized as products
of adjacent vertex signs by fixing the first vertex and solving successively.
This argument applies to open coefficients transforming that way. Already
invariant eigenvalues do not acquire these signs.

## Four classes

Group patterns by $(a,b)=(g_1g_4,g_2g_3)$. For a schedule $z$ put
$A=8(z_1+a z_4)$ and $B=6(z_2+b z_3)$. In this class the rate is
$|g_1 A+g_2 B|^2$, with $g_1,g_2$ free. Its class mean is
$M(a,b)=O(a)+I(b)$ where $O=|A|^2$ and $I=|B|^2$. The root alphabets give

$$
O\in\{0,128,256,128\pm64\sqrt2\},\qquad
I\in\{0,36,72,108,144,72\pm36\sqrt3\}.
$$

Indeed these are 128 and 72 times one plus the cosine of a multiple
of $\pi/4$ and $\pi/6$, respectively. The sets intersect only at zero
(by independence of $1,\sqrt2,\sqrt3$ over the rationals). Hence cancellation
requires both pairs to vanish. Also $O(a)+O(-a)=256$ and
$I(b)+I(-b)=144$, so complementary class means sum to 400.

A line therefore loses either no class or one entire class (exactly when
both within-pair phase ratios are signs). Relative to a lost class, flipping
only $a$, only $b$, or both gives means 256, 144, or 400 respectively.
Deleting the union of the two lines' lost classes leaves at least two classes.

## Comparison

* If the lost sets coincide, including when both are empty, the sum of
  $U-W$ over retained patterns is zero. Each line has the same full sum
  by complementarity and every deleted term is a double zero. Either all
  differences vanish or both signs occur.
* If just one line loses a class, consider its neighbors with means 256
  and 144. Both are retained and complementary. The other line cannot
  have mean 256 at the first neighbor. Otherwise $256-O(a)=I(b)$,
  so $O(-a)=I(b)=0$, giving that line a lost class too.
  The two mean differences are therefore nonzero and opposite.
* If the lost classes are distinct and complementary, the two remaining
  classes have means 256 and 144 in opposite orders on the two lines.
  If they are adjacent, their respective complements remain. At each
  complement the corresponding line has mean 400 and the other has
  256 or 144. Again the mean differences have opposite signs.

Each strict mean comparison supplies a pattern of that sign inside a
wholly retained class. There $U/(U+W)-1/2$ has the sign of $U-W$.
No averaging of shares or inclusion of single-zero patterns is needed.

## Check

Run `python3 -I -B orbit_test.py`.
The standalone check groups schedules by initial rate, then checks shared
signs for each individual in-band assignment. Global sign reversal duplicates
each result, so it fixes the first edge sign positive.

All 24,448 ordered schedule pairs across 35 ordered rate pairs escape
strictly above half with both rates positive. The check expands squared
moduli in the basis $1,\sqrt2,\sqrt3,\sqrt6$ and certifies integer
comparisons using radical bounds, failing if a sign is unresolved.
Controls cover both inclusive endpoints, neighboring values, equal lines,
and coincident, single, adjacent and complementary zero classes.
