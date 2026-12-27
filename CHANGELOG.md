# Changelog

## 0.2.0

Dynkin types no longer depend on node order (B2 with the long root first, shuffled E6 and F4); E6-E8 are recognised and C is told from B. is_irreducible uses Burnside's criterion. NaN or ill-shaped input no longer passes checks or panics; sizes are bounded. Package metadata moved into [package].
A zero or NaN simple root gives no Dynkin type; transposing a ragged matrix no longer panics.
