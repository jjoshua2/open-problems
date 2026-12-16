# SPDX-License-Identifier: Apache-2.0
import star13,star_bank as sb
from residual_more import *
if __name__=='__main__':
    for name,d in read(sys.argv[1]).items():
        if '--sample' in sys.argv:star13.sample(name,d)
        import star_energy
        star_energy.evaluate(name)
        sb.generate(name,[4,8])
        sb.arms(name,[4,8])
        save(root/(name+'_checks.json'),verify(name))
        gaussian(name)
        save(root/(name+'_gauss.json'),score_gauss(name))
        archive(name)
        save(folder/(name+'_polar.json'),score(name))
        calculate(name)
        save(folder/(name+'_edge.json'),evaluate(name))
        if sys.argv[1]=='fifth':
            val=vsbase(name)
            print(name,'vs base',val['value'],val['admit'],flush=True)
            save(folder/(name+'_vsbase.json'),val)
        jax.clear_caches()
