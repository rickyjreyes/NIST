import Lake
open Lake DSL

package coherence

@[default_target]
lean_lib Coherence

require mathlib from git
  "https://github.com/leanprover-community/mathlib4" @ "v4.23.0"
