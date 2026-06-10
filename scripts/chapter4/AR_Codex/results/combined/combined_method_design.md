# Combined Method Design

Generated: 2026-06-10 03:19:00 CEST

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
- V09: delta ARI 0.0362, separation 0.1120
- V03: delta ARI 0.0095, separation 0.0406
- V07: delta ARI -0.0121, separation 0.0672
- V01: delta ARI 0.0000, separation 0.0167
- V10: delta ARI -0.0328, separation 0.0213
- V02: delta ARI -0.0394, separation 0.0402
- V06: delta ARI -0.0653, separation 0.0687
- V08: delta ARI -0.1182, separation 0.0333
- V05: delta ARI -0.1590, separation 0.0136
- V04: delta ARI -0.1671, separation 0.0217