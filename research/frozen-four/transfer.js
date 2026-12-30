// Expose the already constructed vectors before they leave screened().
const fs = require('fs'), mod = {exports:{}};
const source = fs.readFileSync('../blind-triples/gas.js','utf8');
const hook = 'return {rs,hf,doubles,product,unit,opposite,increment:';
if(source.split(hook).length!==2)throw Error('gas version');
const injected = `
    function parts(v){
      const den=N*dot(v,v);
      const T=kin/N+dot(v,action(v,0))/den;
      const V=pot/N+dot(v,action(v,1))/den-dot(v,action(v,0))/den;
      return {T,V};
    }
    return {a:parts(x),b:parts(base.map((u,i)=>u+conn[i])),rs,hf,doubles,product,unit,opposite,increment:`;
new Function('module','require',source.replace(hook,injected))(mod,require);
const {build,test}=mod.exports;
test();
function energy({T,V},r){return T/(r*r)+V/r}
for (const [d,n,R,c,s,targets] of [
 [2,18,25,8,.3,[.1,.5]], [2,26,29,6,.3,[.1,.5]],
 [3,14,32,6,.25,[.1,.2,.3,.4]], [3,14,32,6,.65,[.6,.7]],
 [3,14,32,6,75,[50,100]]]){
 const calc=build(d,n,R,c), {a,b,unit,doubles,residual}=calc.screened(s,true);
 if(Math.max(Math.abs(energy(b,s)-unit),Math.abs(energy(a,s)-doubles))>1e-9)throw Error('source');
 for (const r of targets) console.log(JSON.stringify({
 id:'HEG'+d+'D/'+(d===2?'square':'sc')+'_'+n+'_P_'+n/2+'_'+n/2+'_'+r,
 source:s,sourceEnergy:unit,residual,a,b,E:energy(b,r),control:energy(a,r)}));
}
