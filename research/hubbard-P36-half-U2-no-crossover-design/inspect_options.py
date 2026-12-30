"""Local solver introspection only, no model, no run, no candidate."""
import scipy,inspect,importlib.util
from scipy.optimize._highspy import _core as c,_highs_wrapper
h=c._Highs()
print('scipy',scipy.__version__,'standalone highspy',importlib.util.find_spec('highspy'))
print('bundled HiGHS',c.HIGHS_VERSION_MAJOR,c.HIGHS_VERSION_MINOR,c.HIGHS_VERSION_PATCH)
for n,v in [('solver','ipm'),('run_crossover','off'),('simplex_iteration_limit',0)]:
 print('before',n,h.getOptionValue(n),'set',h.setOptionValue(n,v),'after',h.getOptionValue(n))
 assert h.getOptionValue(n)==(c.HighsStatus.kOk,v)
def cb(kind,msg,out,inp,user): pass
assert h.setCallback(cb,None)==c.HighsStatus.kOk
assert h.startCallback(c.cb.kCallbackLogging)==c.HighsStatus.kOk
assert h.startCallback(c.cb.kCallbackSimplexInterrupt)==c.HighsStatus.kOk
print('callback registration on empty handle OK, input fields',dir(c.cb.HighsCallbackDataIn))
print('callback output fields',dir(c.cb.HighsCallbackDataOut))
print('getSolution fields',dir(h.getSolution()),'empty',h.getSolution().value_valid,len(h.getSolution().col_value))
print('getInfo counters',h.getInfo().ipm_iteration_count,h.getInfo().simplex_iteration_count,h.getInfo().crossover_iteration_count)
s=inspect.getsource(_highs_wrapper)
for i,l in enumerate(s.splitlines()):
 if 'lpFailCondition' in l or 'solution = highs.getSolution()' in l:print('wrapper',i,l)
print('No model passed, no solve invoked.')
