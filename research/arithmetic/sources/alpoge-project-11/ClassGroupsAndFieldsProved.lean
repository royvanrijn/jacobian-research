import Statements.ClassGroupsAndFields
import P.M24334

set_option smartUnfolding false in
theorem w193900.w685450 :
    @ClassGroupsAndFields.AbcStatement.tower = @_root_.w351061.w719260 ∧
    @ClassGroupsAndFields.CountingFields.Subfields = @_root_.w702762.w061165 ∧
    @ClassGroupsAndFields.CountingFields.AtMost = @_root_.w702762.w468562 ∧
    @ClassGroupsAndFields.CountingFields.index = @_root_.w702762.index ∧
    @ClassGroupsAndFields.CountingFields.UnramifiedOutsideWith = @_root_.w702762.w848634 ∧
    @ClassGroupsAndFields.CountingFields.DiscriminantMultiplicityWith = @_root_.w702762.w687192 ∧
    @ClassGroupsAndFields.CountingFields.NearlyLinearWith = @_root_.w702762.w156827 ∧
    @ClassGroupsAndFields.CountingFields.MalleUpperWith = @_root_.w702762.w921125 ∧
    @ClassGroupsAndFields.CountingFields.ClassGroupTorsionWith = @_root_.w702762.w547393 ∧
    @ClassGroupsAndFields.Arithmetic.Variants.ExplicitInequalities.Torsion.UnramifiedOutsideWith = @_root_.w439130.v262029.w451509.v502029.w848634 ∧
    @ClassGroupsAndFields.Arithmetic.Variants.ExplicitInequalities.Torsion.DiscriminantMultiplicityWith = @_root_.w439130.v262029.w451509.v502029.w687192 ∧
    @ClassGroupsAndFields.Arithmetic.Variants.ExplicitInequalities.Torsion.NearlyLinearWith = @_root_.w439130.v262029.w451509.v502029.w156827 ∧
    @ClassGroupsAndFields.Arithmetic.Variants.ExplicitInequalities.Torsion.MalleUpperWith = @_root_.w439130.v262029.w451509.v502029.w921125 ∧
    @ClassGroupsAndFields.Arithmetic.Variants.ExplicitInequalities.Torsion.ClassGroupTorsionWith = @_root_.w439130.v262029.w451509.v502029.w547393 ∧
    @ClassGroupsAndFields.ExplicitBounds.CountingFieldsBounds.TowerConstants.fiveExponentialsConstant = @_root_.w403962.w179356.v298554.w792482 ∧
    @ClassGroupsAndFields.ExplicitBounds.CountingFieldsBounds.TowerConstants.CountsFiveExponentials = @_root_.w403962.w179356.v298554.w756217 ∧
    @ClassGroupsAndFields.ExplicitBounds.CountingFieldsBounds.AllCountsWith = @_root_.w403962.w179356.w932337 ∧
    @ClassGroupsAndFields.ExplicitBounds.CountingFieldsBounds.TowerConstants.towerConst = @_root_.w403962.w179356.v298554.w352827 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

set_option smartUnfolding false in
theorem w193900.w118672 :
    ClassGroupsAndFields.Statement = ((type_of% @w403962.w179356.v298554.w915776) ∧ (type_of% @w403962.w179356.v298554.w379400)) :=
  rfl

set_option smartUnfolding false in
theorem w193900.w765667 : ClassGroupsAndFields.Statement :=
  w193900.w118672.mpr ⟨w403962.w179356.v298554.w915776, w403962.w179356.v298554.w379400⟩
