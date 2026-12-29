
## Numerical note (2026-12-29, after job 11803105, before any converged state)
First levels 0.02, 0.05, 0.1, 0.2 instead of 0.25, and Newton before the energy minimiser: the 25 % step did not converge from zero. Equations, residual limit, rows and classes unchanged.

## Second numerical note (2026-12-29, two converged states, 0.02 and 0.035)
`--robust`: pseudo-time from the first iteration, in its own folder (`n20_together_robust`), started from the two converged states. A state counts only if it meets the same residual limit of the static equation.
Because pseudo-time can cross a snap, a jump of the panel between two states is reported as such, not as a point of a smooth path. Rows and classes unchanged.
