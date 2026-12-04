# .kneedle: Find the knee/elbow point in a vector using the Kneedle algorithm.

Source: `man/dot-kneedle.Rd` | Package: moleculaR 0.9.7

## Find the knee/elbow point in a vector using the Kneedle algorithm.

### Description

This function uses the Kneedle algorithm to find the index of the knee point in the provided x,y-vectors.

### Usage

``` R
.kneedle(x, y, sign = 1)
```

### Arguments

|        |                                                        |
|--------|--------------------------------------------------------|
| `x`    | numeric vector, x-values.                              |
| `y`    | numeric vector, y-values.                              |
| `sign` | +1 for increasing values and -1 for decreasing values. |

### Value

The index of the knee/elbow.
