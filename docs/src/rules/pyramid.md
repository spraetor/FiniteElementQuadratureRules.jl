# Pyramid Rules

Quality markers:
- `P`: positive weights
- `N`: some negative weights
- `I`: all quadrature points are strictly inside the reference element
- `B`: some quadrature points lie on the boundary
- `O`: some quadrature points lie outside the reference element

[Back to Database Overview](index.md)

| Degree | Points | Accuracy | Quality | Orbits | Original | Reference |
| ---: | ---: | ---: | :---: | :--- | :--- | :--- |
| 1 | 1 | `6.67e-33` | PI | `[1, 0, 0, 0]` |  | [JS21](@cite) |
| 1 | 1 | `6.67e-33` | PI | `[1, 0, 0, 0]` |  | [WV15](@cite) |
| 2 | 5 | `4.80e-33` | PI | `[1, 0, 1, 0]` |  | [JS21](@cite) |
| 2 | 5 | `5.30e-33` | PI | `[1, 1, 0, 0]` |  | [WV15](@cite) |
| 3 | 6 | `5.25e-33` | PI | `[2, 0, 1, 0]` |  | [WV15](@cite) |
| 3 | 6 | `7.69e-33` | PI | `[2, 0, 1, 0]` |  | [JS21](@cite) |
| 4 | 10 | `6.10e-33` | PI | `[2, 1, 1, 0]` |  | [JS21](@cite) |
| 4 | 10 | `6.10e-33` | PI | `[2, 1, 1, 0]` |  | [WV15](@cite) |
| 5 | 15 | `1.52e-32` | PI | `[3, 1, 2, 0]` |  | [WV15](@cite) |
| 5 | 15 | `1.71e-32` | PI | `[3, 1, 2, 0]` |  | [JS21](@cite) |
| 6 | 23 | `2.83e-32` | PI | `[3, 2, 3, 0]` |  | [JS21](@cite) |
| 6 | 24 | `1.83e-32` | PI | `[4, 2, 3, 0]` |  | [WV15](@cite) |
| 7 | 31 | `1.86e-32` | PI | `[3, 2, 5, 0]` |  | [JS21](@cite) |
| 7 | 31 | `2.52e-32` | PI | `[3, 2, 5, 0]` |  | [WV15](@cite) |
| 8 | 47 | `2.59e-32` | PI | `[3, 4, 5, 1]` |  | [JS21](@cite) |
| 8 | 47 | `5.37e-32` | PI | `[3, 3, 6, 1]` |  | [WV15](@cite) |
| 9 | 62 | `2.70e-32` | PI | `[2, 4, 9, 1]` |  | [WV15](@cite) |
| 9 | 62 | `4.60e-32` | PI | `[2, 6, 5, 2]` |  | [JS21](@cite) |
| 10 | 80 | `5.07e-32` | PI | `[4, 6, 7, 3]` |  | [JS21](@cite) |
| 10 | 83 | `4.68e-32` | PI | `[3, 3, 9, 4]` |  | [WV15](@cite) |
| 11 | 103 | `1.03e-31` | PI | `[3, 8, 11, 3]` |  | [JS21](@cite) |
| 12 | 127 | `2.14e-31` | PI | `[3, 9, 12, 5]` |  | [JS21](@cite) |
| 13 | 152 | `3.30e-31` | PI | `[4, 8, 15, 7]` |  | [JS21](@cite) |
| 14 | 184 | `4.62e-31` | PI | `[4, 12, 17, 8]` |  | [JS21](@cite) |
| 15 | 234 | `1.32e-30` | PI | `[2, 13, 23, 11]` |  | [JS21](@cite) |
| 16 | 285 | `1.27e-30` | PI | `[1, 13, 22, 18]` |  | [JS21](@cite) |
| 17 | 319 | `3.57e-30` | PI | `[3, 13, 28, 19]` |  | [JS21](@cite) |
| 18 | 357 | `1.13e-29` | PI | `[1, 14, 31, 22]` |  | [JS21](@cite) |
| 19 | 418 | `1.76e-29` | PI | `[2, 17, 29, 29]` |  | [JS21](@cite) |
| 20 | 489 | `3.13e-29` | PI | `[1, 19, 31, 36]` |  | [JS21](@cite) |
