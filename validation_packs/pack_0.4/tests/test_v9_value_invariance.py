import numpy as np
from srvt_v3.value_rules import migration_inhibition,demand_from_w0
from srvt_v3.branching import sigmoid_demand,branch_probability

def test_value_rules_have_no_pi_argument_or_effect():
    w=np.linspace(0,0.2,100)
    xi=migration_inhibition(w)
    p=branch_probability(.286,sigmoid_demand(demand_from_w0(w)),.21/24)
    for _pi in [0,.001,1,30,1e4]:
        assert np.array_equal(xi,migration_inhibition(w))
        assert np.array_equal(p,branch_probability(.286,sigmoid_demand(demand_from_w0(w)),.21/24))
