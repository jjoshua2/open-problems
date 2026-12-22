import flow_build as fb,inspect
code=inspect.getsource(fb.build).replace('competition/direct{name}','spinsector/wide{name}').replace("competition/crowd.h","spinsector/wide.h")
code=code.replace(".read_text().replace(' return value;'",""" .read_text().replace('div,norm;', 'div,norm,rad;').replace('t/=k*k;', 't/=k*k;e.rad=t;').replace(' return value;'""")
env=vars(fb).copy();exec(code,env);env['build'](True)
