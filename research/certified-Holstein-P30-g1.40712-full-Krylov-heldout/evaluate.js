function evalHeld(rows){
const G=140712472795n,D=128n*10n**22n,S=10n**90n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),E=new Map;
function exp(d){if(E.has(d))return E.get(d);let n=G*G*BigInt(d),h=0n,k=1n;while(8n*n>D*k){h++;k*=2n}let x=[fl(n*S,D*k),ce(n*S,D*k)],t=[S,S],v=[S,S],low;for(let j=1n;j<=80n;j++){t=[fl(t[0]*x[0],S*j),ce(t[1]*x[1],S*j)];v=j%2n?[v[0]-t[1],v[1]-t[0]]:[v[0]+t[0],v[1]+t[1]];if(j===79n)low=v[0]}v=[low,v[1]];for(let j=0n;j<h;j++)v=[fl(v[0]*v[0],S),ce(v[1]*v[1],S)];E.set(d,v);return v}
function sum(g){let l=0n,h=0n;for(let [d,c0]of g){let c=BigInt(c0),e=exp(d);l+=c*(c>=0n?e[0]:e[1]);h+=c*(c>=0n?e[1]:e[0])}return[l,h]}
let M=rows.slice(0,3).flatMap(r=>[sum(r.sg),sum(r.hg)]),norm=M[0][0],mid=M.map((v,k)=>Number((v[0]+v[1])*10n**28n/(2n*norm*D**BigInt(k)))/1e28);return {D:String(D),moments:M.map(v=>v.map(String)),mid,exp:[...E].map(([d,v])=>[d,...v.map(String)])}}
