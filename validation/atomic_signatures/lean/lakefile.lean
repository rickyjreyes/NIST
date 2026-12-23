import Lake
open Lake DSL

package harmonic_scale

@[default_target]
lean_lib HarmonicScale

require mathlib from git
  "https://github.com/leanprover-community/mathlib4" @ "v4.23.0"
