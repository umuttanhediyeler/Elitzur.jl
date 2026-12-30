# Elitzur.jl

Open-system Quantum Zeno & Interaction-Free Imaging in Julia.

## Usage

```julia
using Elitzur

hw = HardwareParams(0.005, 0.95, 1e-5, 0.002)
obj = ObjectParams(0.25, 0.0)
thetas = fill((pi / 2) / 20, 20)
res = run_zeno_protocol(thetas, hw, obj)
println("P(det0)=", round(res.p_det0; digits=4), " P(abs)=", round(res.p_absorbed; digits=4))
```

## API Reference

```@autodocs
Modules = [Elitzur, Elitzur.ZenoCore, Elitzur.ZenoMetrology, Elitzur.ZenoOptimizer, Elitzur.ZenoPhaseDiagram, Elitzur.ZenoImaging2D, Elitzur.ZenoReporting]
Private = false
```
