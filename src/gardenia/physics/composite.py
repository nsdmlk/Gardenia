"""Replaceable MRE contributions; the original MagneticIsland stays an oracle."""
from dataclasses import dataclass, asdict
import math
from gardenia.physics.mre import MREParameters, profile, efficiency
from gardenia.environment.contracts import LegacyECCDAction
from gardenia.validation import finite_real, positive_real


@dataclass(frozen=True)
class EquilibriumContext:
    parameters: MREParameters = MREParameters()
    width_convention: str = 'full_width_m'
    eccd_convention: str = 'normalized_index_divided_by_rs'
    current_convention: str = 'effective_ring_current'

    def __post_init__(self):
        if not isinstance(self.parameters, MREParameters):
            raise ValueError('MREParameters context required')


@dataclass(frozen=True)
class TermRequirements:
    width_convention: str = 'full_width_m'
    eccd_convention: str = 'normalized_index_divided_by_rs'
    current_convention: str = 'effective_ring_current'
    positive_fields: tuple = ('rs', 'btheta', 'lq', 'lp', 'epsilon')
    units: str = '1/m'

    def validate(self, context):
        if self.units != '1/m':
            raise ValueError('Contribution units must be 1/m')
        for field in ('width_convention','eccd_convention','current_convention'):
            if getattr(context, field) != getattr(self, field):
                raise ValueError(f'Incompatible {field}')
        for field in self.positive_fields:
            if field not in MREParameters.__dataclass_fields__ and field not in ('rs','btheta','lq','lp','epsilon'):
                raise ValueError(f'Missing equilibrium field: {field}')
            positive_real(field, getattr(context.parameters,field))


@dataclass(frozen=True)
class ClassicalTerm:
    requirements: TermRequirements = TermRequirements()
    def evaluate(self,s,w,context,applied):
        p=context.parameters
        return -p.m/p.rs-w/(2.44*p.a_m**2)


@dataclass(frozen=True)
class BootstrapTerm:
    requirements: TermRequirements = TermRequirements()
    def evaluate(self,s,w,context,applied):
        p=context.parameters
        return math.sqrt(p.epsilon)*p.beta_p*(p.lq/p.lp)/w*(
            w*w/(w*w+(.01*p.rs)**2)+w*w/(w*w+28*(.02*p.rs)**2)-(.015*p.rs/w)**2)


@dataclass(frozen=True)
class ECCDTerm:
    scenario: str
    requirements: TermRequirements = TermRequirements()
    def __post_init__(self):
        if self.scenario not in ('A','B'):
            raise ValueError('scenario must be A or B')
    def diagnostics(self,w,context,applied):
        p=context.parameters
        j,d=profile(w,self.scenario)
        current=p.current_factor*math.pi**1.5*p.rs*d*j
        eta=efficiency(w/d)
        overlap=math.exp(-(applied.offset_m/d)**2)
        return dict(j0_A_per_m2=j,d_m=d,I_cd_A=current,eta_cd=eta,overlap=overlap)
    def evaluate(self,s,w,context,applied):
        p=context.parameters
        d=self.diagnostics(w,context,applied)
        return -(16/math.pi)*(4*math.pi*1e-7)*p.lq*d['I_cd_A']*d['eta_cd']*d['overlap']/(p.rs*p.btheta*w*w) if applied.enabled else 0.


@dataclass(frozen=True)
class ConstantTestTerm:
    """Synthetic contribution in 1/m; not a physical alternative."""
    value: float
    requirements: TermRequirements = TermRequirements()
    def __post_init__(self):
        finite_real('test contribution',self.value)
    def evaluate(self,s,w,context,applied):
        return self.value


@dataclass(frozen=True)
class CompositeMRE:
    context: EquilibriumContext
    classical: object
    bootstrap: object
    eccd: object

    def __post_init__(self):
        if not isinstance(self.context,EquilibriumContext):
            raise ValueError('Equilibrium context required')
        for term in (self.classical,self.bootstrap,self.eccd):
            if not isinstance(term.requirements,TermRequirements):
                raise ValueError('Explicit term requirements required')
            term.requirements.validate(self.context)

    def contributions(self,s,w,applied):
        positive_real('W',w)
        if not isinstance(applied,LegacyECCDAction):
            raise ValueError('LegacyECCDAction required')
        return {key:finite_real(key,term.evaluate(s,w,self.context,applied)) for key,term in
                (('D_class_per_m',self.classical),('D_bs_per_m',self.bootstrap),('D_cd_per_m',self.eccd))}

    def rhs_norm(self,s,w,applied):
        return finite_real('MRE derivative',self.context.parameters.rs**2*sum(self.contributions(s,w,applied).values()))

    def description(self):
        return {'context':asdict(self.context), 'components':{
            key:{'id':type(term).__name__,'version':'1','parameters':asdict(term)}
            for key,term in (('classical',self.classical),('bootstrap',self.bootstrap),('eccd',self.eccd))}}


def legacy_mre(scenario,parameters=MREParameters()):
    return CompositeMRE(EquilibriumContext(parameters),ClassicalTerm(),BootstrapTerm(),ECCDTerm(scenario))


def legacy_diagnostics(model,s,w,applied):
    # Explicit optional diagnostic provider, never discovered by method name.
    terms=model.contributions(s,w,applied)
    return {**model.eccd.diagnostics(w,model.context,applied),**terms,
            'dw_ds':model.context.parameters.rs**2*sum(terms.values())}
