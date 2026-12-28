# Electrical Pulse Stimulation After the ModelingToolkit 11 Upgrade

After the ModelingToolkit 11 upgrade (commit `4b26d82`), electrical pulses are applied exclusively through `DiffEqCallbacks.PresetTimeCallback`s built by `build_stim_callbacks`, which mutate a `@discretes`-declared `iStim(t)` parameter at solve time.

## How It Works

1. **`iStim` is declared with `@discretes`** in `Startup/src/Startup.jl` (lines 27–29):
   ```julia
   @discretes begin
       iStim(t) = 0μAcm⁻²       # Stimulation current
   end
   ```
   Previously `iStim(t)` was declared in `@parameters`, which ModelingToolkit 11 rejects when mutated through `integrator.ps`. Declaring it with `@discretes` keeps it writable via `integrator.ps[sym]`. It enters the membrane potential (`D(vm)`) and intracellular potassium (`D(k_i)`) equations (`Startup/src/Startup.jl`, lines 112–114).

2. **Pulses are scheduled with `build_stim_callbacks`** in `Startup/src/utils.jl` (lines 165–181):
   ```julia
   function build_stim_callbacks(sym, endtime; period=1second, duty=0.5ms, starttime=zero(endtime), strength=-80μAμF, baseline=0μAμF, proposeddt=duty)
       rise! = (integrator) -> begin
           integrator.ps[sym] = strength
           set_proposed_dt!(integrator, proposeddt)
       end

       fall! = (integrator) -> begin
           integrator.ps[sym] = baseline
           set_proposed_dt!(integrator, proposeddt)
       end

       ts = starttime:period:endtime

       riseevents = PresetTimeCallback(ts, rise!)
       fallevents = PresetTimeCallback(ts .+ duty, fall!)
       return CallbackSet(riseevents, fallevents)
   end
   ```
   It returns a `CallbackSet` containing two `PresetTimeCallback`s:
   - `riseevents` at `starttime:period:endtime`, setting `iStim` to `strength` (default `-80μAμF`).
   - `fallevents` at `ts .+ duty` (default `0.5ms` later), resetting `iStim` to `baseline` (default `0μAμF`).

   Each event also calls `set_proposed_dt!(integrator, proposeddt)` (defaulting to `duty`) so the adaptive solver does not step over the brief pulse.

3. **Notebooks pass the returned `CallbackSet` to `solve`**:
   - `docs/dox.jl` (lines 20–21)
   - `docs/hypoxia-reperfusion.jl` (lines 23–24)
   - `docs/u0.jl` (lines 22–23)

   ```julia
   @unpack iStim = sys
   callback = build_stim_callbacks(iStim, tend; period=bcl)
   ```

## Removed / Disabled Path

The older symbolic-event path (`build_model(; bcl > 0, duty > 0, istim != 0)` using `ModelingToolkit.SymbolicDiscreteCallback` and `discrete_events = [...]`) now throws an `ArgumentError` in `Startup/src/Startup.jl` (lines 131–139). Under ModelingToolkit 11, `SymbolicDiscreteCallback` required `iStim` to be a discrete parameter, and declaring it as such caused the parameter-binding compiler to reject the force-model constants.
