function basis(M){let pc=x=>{let a=0;for(;x;x&=x-1)a++;return a},m=Array.from({length:16},(_,i)=>i).filter(x=>pc(x)===2),states=[],index=new Map,ener=[-2,0,2,0],key=(em,p)=>em+'/'+p.join('/');for(let r=0;r<=M;r++)for(let a=0;a<=r;a++)for(let b=0;b<=r-a;b++){let p=[a,b,r-a-b];for(let u of m)for(let d of m){let em=u|d<<4,occ=[];for(let i=0;i<8;i++)if(em>>i&1)occ.push(i);if((occ.reduce((s,i)=>s+i%4,0)+p[0]+2*p[1]+3*p[2])%4)continue;index.set(key(em,p),states.length);states.push({em,p,r,diag:4*r+occ.reduce((s,i)=>s+ener[i%4],0)-4,occ})}}
let edges=[];for(let [i,s]of states.entries())if(s.r<M)for(let k of s.occ)for(let b=1;b<=3;b++){let j=k-k%4+(k%4-b+4)%4;if(s.em>>j&1)continue;let l=Math.min(k,j),h=Math.max(k,j),sign=pc(s.em&(((1<<h)-1)^((1<<(l+1))-1)))%2?1:-1,p=s.p.slice();p[b-1]++;let t=index.get(key(s.em^(1<<k)^(1<<j),p));if(t===undefined)throw Error('edge');edges.push([i,t,sign,p[b-1]])}
return{states,edges}}
function moment(q,basis){
 let {states,edges}=basis(8),F=[1n];for(let i=1;i<=8;i++)F.push(F.at(-1)*BigInt(i));
 let w=states.map(s=>F[8]/s.p.reduce((p,n)=>p*F[n],1n));
 let x=states.map((s,i)=>BigInt(q[i]??0)),apply=x=>{let y=states.map((s,i)=>BigInt(s.diag+10)*x[i]);for(let [i,j,sg,n] of edges){y[j]+=BigInt(sg*n)*x[i];y[i]+=BigInt(sg)*x[j]}return y};
 let y=apply(x),z=apply(y),dot=(a,b)=>a.reduce((s,t,i)=>s+t*b[i]*w[i],0n);
 let m=[dot(x,x),dot(x,y),dot(y,y),dot(y,z),dot(z,z)];if(dot(x,z)!==m[2])throw Error("symmetry");
 if(z.some((v,i)=>states[i].r>8&&v))throw Error("tail");
 return {m:m.map(String),count:states.length,edges:edges.length,nnz:[x,y,z].map(a=>a.filter(v=>v!==0n).length)};
}
function certify(m,props){
 let [a,b,c,d,e]=m.map(BigInt),S=10n**12n,fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ce=(x,y)=>-fl(-x,y);
 let rays={old:["1","0"],ritz:props.ritz.q,variance:props.variance.q,temple:props.temple.q};
 let rows={};for(let [name,[x,y]]of Object.entries(rays)){x=BigInt(x);y=BigInt(y);let N=a*x*x+2n*b*x*y+c*y*y,H=b*x*x+2n*c*x*y+d*y*y,K=c*x*x+2n*d*x*y+e*y*y,V=N*K-H*H,D=-3n*N-20n*H;if(N<=0n||D<=0n||V<0n)throw Error("domain");let lo=fl(((H-10n*N)*D-20n*V)*S,N*D),up=ce((H-10n*N)*S,N);rows[name]={q:[x,y],N,H,K,V,D,lo,up};}
 let r=rows.ritz.up, test=E=>{let z=E+10n*S,A=b*S-z*a,B=c*S-z*b,C=d*S-z*c;return [A,A*C-B*B];};
 let low=r-1n, piv=test(low);if(piv.some(x=>x<=0n))throw Error("Ritz precision");
 let w=r-rows.ritz.lo;for(let k of Object.keys(rows)){let t=rows[k];t.width=r-t.lo;t.gainPPM=fl((w-t.width)*1000000n,w);t.pass=t.width*5n<=w*4n;}
 return JSON.parse(JSON.stringify({rows,ritzFloor:low,ritzPivots:piv,active:["-10.291999438226","-10.291988626865"]},(_,v)=>typeof v==="bigint"?String(v):v))
}
function optimal(m,result){
 let [a,b,c,d,e]=m.map(BigInt),S=10n**12n,r=BigInt(result.rows.ritz.up),w=BigInt(result.rows.ritz.width),gate=r-4n*w/5n;
 // shifted H'=H+10, β'=-3/20. (H'-β')(H'-L') on span.
 function piv(L){let ell=L+10n*S,mat=[[20n*S*c-(20n*ell-3n*S)*b-3n*ell*a,20n*S*d-(20n*ell-3n*S)*c-3n*ell*b],[20n*S*d-(20n*ell-3n*S)*c-3n*ell*b,20n*S*e-(20n*ell-3n*S)*d-3n*ell*c]];return [mat[0][0],mat[0][0]*mat[1][1]-mat[0][1]**2n];}
 let lower=BigInt(result.rows.temple.lo),upper=lower+1n;while(piv(upper).some(x=>x<=0n))upper++;
 let p=piv(gate);if(p.some(x=>x<=0n))throw Error("gate not globally excluded");
 return JSON.parse(JSON.stringify({gate,bestTemple:[lower,upper],upperPivots:piv(upper),gatePivots:p},(_,v)=>typeof v==="bigint"?String(v):v));
}
const q=JSON.parse(require("fs").readFileSync(process.argv[2],"utf8")).q,props={"ritz":{"c":0.991344508771826,"d":-0.029661121051668595,"e":-0.29191937899008724,"v":0.0015375739358807344,"lo":-0.3027535155739863,"t":-0.002515869234562656,"q":["1000000000000","-29920094164"]},"variance":{"c":0.9928690439519394,"d":-0.024438332107242177,"e":-0.29191276257775295,"v":0.00126683550194219,"lo":-0.300839623551572,"t":-0.0020728692942777764,"q":["1000000000000","-24613852407"]},"temple":{"c":0.9928740143472436,"d":-0.02442130330897183,"e":-0.29191271936216007,"v":0.0012668383804505245,"lo":-0.30083960333806053,"t":-0.002071424902598259,"q":["1000000000000","-24596578172"]},"old":{"c":1,"d":0,"e":-0.2917059815698974,"v":0.0071944912679369755,"lo":-0.34247653612399886}};const m=moment(q,basis),r=certify(m.m,props),o=optimal(m.m,r);console.log(JSON.stringify({m,r,o},null,2));