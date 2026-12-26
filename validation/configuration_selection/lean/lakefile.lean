import Lake
open Lake DSL

package configuration_selection

@[default_target]
lean_lib ConfigurationSelection

require mathlib from git
  "https://github.com/leanprover-community/mathlib4" @ "v4.23.0"
