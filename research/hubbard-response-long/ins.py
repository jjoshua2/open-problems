import sys; d=sys.argv[1]
s=open(d+'/fast_host.cpp').read()
s=s.replace('struct Fast {','static double TT[12]; static thread_local double T0; struct Rep{ ~Rep(){ const char*n[]={"propose","rows","solve","inner","contract","accept","#near","#accept"}; for(int i=0;i<8;i++) fprintf(stderr,"%s %.3f | ",n[i],TT[i]); fprintf(stderr,"\\n"); } } rep_; static void lap(int k){ double t=omp_get_wtime(),d=t-T0;\n#pragma omp atomic\nTT[k]+=d;\nT0=omp_get_wtime(); }\nstruct Fast {',1)
s=s.replace('double r = c.propose(at[0]','T0=omp_get_wtime(); TT[6]++; double r = c.propose(at[0]').replace('double factor(){','double factor(){ lap(0);',1).replace('    inv_s(); {','lap(1); inv_s(); {').replace('    memcpy(Gn.data(),Gl.data()','lap(2); memcpy(Gn.data(),Gl.data()').replace('    int8_t*st=s.data(); st[site[0]]=ns_[0];st[site[1]]=ns_[1]; patch(st); csn','lap(3); int8_t*st=s.data(); st[site[0]]=ns_[0];st[site[1]]=ns_[1]; patch(st); csn').replace('patch(st); return c0+csn;','patch(st); lap(4); return c0+csn;')
s=s.replace('c->accept(); step++;','T0=omp_get_wtime(); c->accept(); lap(5); TT[7]++; step++;')
open(d+'/fast_host.cpp','w').write(s)
