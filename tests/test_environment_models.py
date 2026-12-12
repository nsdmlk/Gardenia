from dataclasses import replace
import numpy as np
import pytest
from gardenia.physics.composite import legacy_mre,legacy_diagnostics,ConstantTestTerm,TermRequirements
from gardenia.physics.mre import MagneticIsland,MREParameters
from gardenia.environment.contracts import LegacyECCDAction


def test_a2_10_replace_each_contribution():
    base=legacy_mre('A');action=LegacyECCDAction(True,.01)
    fields=('classical','bootstrap','eccd')
    keys=('D_class_per_m','D_bs_per_m','D_cd_per_m')
    original=base.contributions(0,.12,action)
    for field,key in zip(fields,keys):
        model=replace(base,**{field:ConstantTestTerm(.4)})
        actual=model.contributions(0,.12,action)
        assert actual=={**original,key:.4}
        assert model.rhs_norm(0,.12,action)==pytest.approx(base.context.parameters.rs**2*sum(actual.values()))
        assert model.rhs_norm(0,.12,action)==model.rhs_norm(0,.12,action)


@pytest.mark.parametrize('requirements',[
    TermRequirements(width_convention='half_width'),TermRequirements(units='dimensionless'),
    TermRequirements(positive_fields=('unknown_field',)),TermRequirements(current_convention='other'),
])
def test_a2_09_incompatible_context(requirements):
    with pytest.raises(ValueError):replace(legacy_mre('A'),classical=ConstantTestTerm(.4,requirements))


@pytest.mark.parametrize('scenario',['A','B'])
def test_a2_11_rhs_and_diagnostics(scenario):
    p=MREParameters();model=legacy_mre(scenario,p)
    breakpoint=MagneticIsland(p,scenario).breakpoint
    widths=np.r_[np.linspace(.001,.2047,101),breakpoint-1e-12,breakpoint,breakpoint+1e-12]
    for offset in (0,.01,.02):
        for enabled in (False,True):
            old=MagneticIsland(p,scenario,offset,enabled)
            action=LegacyECCDAction(enabled,offset)
            for w in widths:
                got=legacy_diagnostics(model,0,float(w),action)
                for key,expected in old.diagnostics(float(w)).items():
                    assert abs(got[key]-expected)<=1e-12+1e-12*abs(expected)
                assert model.rhs_norm(0,w,action)==pytest.approx(old(0,w),abs=1e-12,rel=1e-12)
                if not enabled:assert got['D_cd_per_m']==0


def test_a2_10_components_run_through_unchanged_environment():
    from gardenia.environment.config import legacy_definition
    from gardenia.environment.core import Environment,EpisodeConfig,run_schedule
    from gardenia.environment.contracts import TimeScale
    definition=legacy_definition('A')
    config=EpisodeConfig(TimeScale(1.,'synthetic','component integration test'),.12,.001,.001,.0005)
    for field in ('classical','bootstrap','eccd'):
        model=replace(legacy_mre('A'),**{field:ConstantTestTerm(.4)})
        custom=replace(definition,factory=lambda model=model:model,diagnostics=None,
                       description={**definition.description,'source':'python_api','id':'synthetic_term_test',
                                    'parameters':model.description()})
        e=Environment(custom,config)
        run_schedule(e,[(0,LegacyECCDAction(True,0.))])
        assert e.status=='horizon_reached' and e.state.w_m>0
