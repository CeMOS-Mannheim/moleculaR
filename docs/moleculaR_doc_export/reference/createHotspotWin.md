# createHotspotWin: Create a Hotspot Window for Simulation

Source: `man/createHotspotWin.Rd` | Package: moleculaR 0.9.7

## Create a Hotspot Window for Simulation

### Description

Create a Hotspot Window for Simulation

### Usage

``` R
createHotspotWin(shape = "centralCircle", radius = 25, backgroundLength = 100)
```

### Arguments

|  |  |
|----|----|
| `shape` | centralCircle, multiCircle, or donut. |
| `radius` | One radius, five radii for multiCircle, or inner/outer donut radii. |
| `backgroundLength` | Side length of the square containing the hotspot. |

### Value

A spatstat owin describing the hotspot geometry.
