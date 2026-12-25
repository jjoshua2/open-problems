"""Remeasure the 64 confirmations with the joint shift and anchor proposal."""
from bounded import remeasure
from digest import shift_stats
from report import jobs,read
from verify import save
import numpy as np


def main():
    values={}
    for r in (30,31):
        for keys in jobs(64,r,"VWXYZ")[2:]:
            for key in keys:
                remeasure(key)
        for stages in ("VWXYZ","TUVWXYZ"):
            c=read(f"direct64r{r}"+stages)["comparison"]
            pairs=[shift_stats(keys)[0] for keys in jobs(64,r,stages)[2:]]
            v,e=np.array(pairs).T
            old,new,change=v.mean(1)
            se=np.linalg.norm(e,axis=1)/2
            np.testing.assert_allclose([old,se[0]],c["crystal"]["E"],rtol=0.,atol=1e-7)
            f,s=c["gas"]["E"]
            fields=dict(old=c["E"],new=[f-new,np.hypot(s,se[1])],
                        crystalChange=[change,se[2]])
            print(r,stages,fields,flush=True)
            values[str(r)+stages]=fields
    save("extended",values)


if __name__=="__main__":
    main()
