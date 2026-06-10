# Combined Method Design

Generated: 2026-06-10 03:16:40 CEST

Included components:
- V07 correlation-aware region choice
- V09 exchangeability score
- V05 multi-q reliability weighting

Excluded components:
- V08 latent score model: supported but separate clustering geometry
- V10 multi-region surface: slower and lower quick evidence than V07/V09
- V01/V02/V03/V04/V06 direct transforms: weaker quick evidence

C01 definition:
- For each q in the configured grid, choose folded upper/lower counts for nonnegative Kendall-rho pairs and NW/SE counts for negative pairs.
- Convert each pair/q count ratio to a standardized exchangeability score `1 - exp(-Z^2)`.
- Aggregate q-level scores with inverse-variance weights and median-bootstrap the resulting distance matrix.

Evidence basis:
- V07: delta ARI 0.4644, separation 0.1079
- V08: delta ARI 0.2929, separation 0.0341
- V09: delta ARI 0.2271, separation 0.1260
- V02: delta ARI 0.1891, separation 0.0643
- V03: delta ARI 0.1409, separation -0.0013
- V10: delta ARI 0.1355, separation 0.0200
- V06: delta ARI 0.1286, separation 0.0199
- V05: delta ARI 0.1130, separation 0.0521
- V04: delta ARI 0.0881, separation 0.0419
- V01: delta ARI 0.0000, separation 0.0021