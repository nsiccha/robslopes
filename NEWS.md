# robslopes 1.1.4.9000

- Theil-Sen rank selection uses exact rational arithmetic on the stored finite input coordinates for intersection ordering, pivots and tie decisions. The selected slope is converted to double only on return; intercept calculation is unchanged. This may change results when rounded pair differences or projections created spurious ties.
- Repeated pivots are resolved using strict/equal rank blocks. Interval contraction no longer falls back to enumerating an unbounded population; final enumeration is limited to 20 times the observation count.
- Coincident observations are excluded from the intersection population. The internal intersection-count API uses the same exact geometry. Other estimators retain their existing implementations.
- Added Boost headers (BH) as a build dependency and independent bounded rational-reference fixtures with permutation, translation, duplicate, near-tie and large-degeneracy checks.
