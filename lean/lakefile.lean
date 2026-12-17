import Lake
open Lake DSL

package kingMoser where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib KingMoser where
