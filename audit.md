# Scope and checks

The ordinary plate-ball cut-time problem concerns how long a prescribed motion minimizes distance to its exact configuration. The present question compares minima under a separate area constraint, a half-turn with free axis and a derivative constraint on the angle. Related work on uncertain radii includes iterative control. Our comparison uses one unmodified track. We have not located the stated comparison in the sources checked. This search is limited by indexing and access.

## Analytic checks

- At a half-turn the trace of a rotation is stationary to first order even without robustness. The scalar part of the quaternion lift avoids that degeneracy. Both the scalar and its scale derivative must vanish.
- Reversal of the order of velocities leaves a point-symmetric closed path when the velocity list is palindromic. Opposite halves have opposite signed areas. Cyclic changes of the initial point conjugate the final rotation and preserve the scalar condition.
- The stationary-curve argument is applied before the first ordinary half-turn. The norm multiplier cannot vanish because the exceptional controls trace a line or circle with zero net traversal and identity rotation.
- The turning lemma uses a change of variable after pairing the two signs of the curvature offset. Its proof controls complete oscillations. For nonzero pressure the number of full oscillations is at least two. The variance comparison needs only scales through eleven.
- The ordinary estimate bounds a robust shape at a smaller scale. The robust trajectory itself need not be a stationary curve of the ordinary problem.
- The analytic comparisons require expert review. No conclusion about a robust minimizer follows from ordinary uniqueness, a successful symmetric polygon or a local search alone.

## Separate calculations

Time-domain matrix integration checks the ordinary optimal curve at four scales. The polygon uses a two-variable enclosure with exact decimal centers. Independent quaternion multiplication checks both nominal constraints and demonstrates a varying axis. In particular the polygon does not solve a problem requiring robustness of the full orientation. Floating-point figures and checks are diagnostics.
