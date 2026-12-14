# Examples

- `quickstart.py`: build a FLASH sequence with `mr1.seq`, simulate it with the PDG model and reconstruct it.
- `optimize_flip_angles.py`: optimize the flip angles of an echo train with gradients through the simulation.
- [cramer_rao.py](cramer_rao.py) estimates M0 and T2 precision for two acquisition windows.
- `rf_small_tip.py`: design a slice-selective pulse by least squares and check its exact profile.
- `rf_spsp_13c.py`: a spectral-spatial pulse that excites lactate only, for hyperpolarized 13C.

The ready-made sequences are in `mr1.library`, see [docs/library.md](../docs/library.md).
