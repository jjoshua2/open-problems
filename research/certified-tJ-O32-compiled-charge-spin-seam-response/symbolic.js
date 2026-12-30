function makeO32(){
const pc=x=>{let p=0;while(x){x&=x-1;p++}return p},bit=i=>1<<i,occ=(w,i)=>((w>>(2*i))&3)!==0,sp=(w,i)=>w>>(2*i)&3,sg=(w,m)=>pc(w&(bit(m)-1))%2?-1:1;
function base(t,rev){let n=2*t.L,words=[],k=t.L-1,comb=[];for(let x=0;x<1<<(n-1);x++)if(pc(x)===k)comb.push(x);for(let h=0;h<n;h++)for(let x of comb){let w=0,j=0;for(let i=0;i<n;i++)if(i!==h){let d=(x>>j++&1)^rev;w|=bit(2*i+d)}words.push(w)}if(words.length!==t.q.length)throw Error("base");return{n,L:t.L,words,q:t.q,sector:[t.L+(rev?-1:0),t.L-(rev?0:1)]}}
function localEdges(L){let a=[];for(let y=0;y<2;y++)for(let i=0;i<L;i++){if(i+1<L)a.push([y*L+i,y*L+i+1]);if(y===0)a.push([i,i+L])}return a}
const tiles=[{n:16,L:4,sector:[7,7]},{n:16,L:4,sector:[7,7]}];let ops=[new Map,new Map],terms=[[[],[],[],[]],[[],[],[],[]]]; // not used
function op(t,k,i=-1,s=-1,p=0){let id=k+":"+i+":"+s+":"+p;if(!ops[t].has(id))ops[t].set(id,{id,k,i,s,p});return id}
const Id=[op(0,"I"),op(1,"I")],K=[op(0,"K"),op(1,"K")],comp=[[[1,...Id]],[[1,K[0],Id[1]],[1,Id[0],K[1]]],[],[]],seams=[];
for(let y=0;y<4;y++)for(let [i,j]of [[4*y+3,4*y]]){seams.push([i,j]);for(let s=0;s<2;s++){
comp[2].push([-10,op(0,"cr",i,s,1),op(1,"an",j,s)], [10,op(0,"an",i,s,1),op(1,"cr",j,s)]);
comp[3].push([-2,op(0,"n",i,s),op(1,"n",j,1-s)],[2,op(0,"flip",i,s),op(1,"flip",j,1-s)]);
}}
let h=[...comp[1],...comp[2],...comp[3]],first=ops.map(m=>[...m.keys()]);function delta(a){if(a.k==="cr")return a.s===0?[1,0]:[0,1];if(a.k==="an")return a.s===0?[-1,0]:[0,-1];if(a.k==="flip")return a.s===0?[1,-1]:[-1,1];return[0,0]}
function sec(t,id){let d=delta(ops[t].get(id));return tiles[t].sector.map((x,i)=>x+d[i])}
function compatible(t,a,b,c){let x=sec(t,a),y=sec(t,c),d=delta(ops[t].get(b));return x[0]===y[0]+d[0]&&x[1]===y[1]+d[1]}
function sectorSize(n,u,d){let choose=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v)};return choose(n,u)*choose(n-u,d)}
function apply(t,id,w,emit){let a=ops[t].get(id),{k,i,s,p}=a,par=p&&pc(w)%2?-1:1,m=2*i+s;if(k==="I"){emit(w,1);return}if(k==="n"){if(w&bit(m))emit(w,1);return}if(k==="cr"){if(!occ(w,i))emit(w|bit(m),par*sg(w,m));return}if(k==="an"){if(w&bit(m))emit(w^bit(m),par*sg(w,m));return}if(k==="flip"){if(sp(w,i)===(1<<(1-s)))emit(w^((3)<<(2*i)),1);return}
if(k==="K"){for(let [i,j]of localEdges(tiles[t].L)){let x=sp(w,i),y=sp(w,j);if(x&&y){if(x!==y){emit(w,-1);emit(w^(3<<(2*i))^(3<<(2*j)),1)}}else if(x||y){let from=x?i:j,to=x?j:i,s=(x||y)===2?1:0,a=2*from+s,b=2*to+s,wa=w^bit(a);emit(wa|bit(b),-4*sg(w,a)*sg(wa,b))}}return}throw Error("op")}
function demands(){let cells=[new Map,new Map],global={G:0,H:0};function need(list,kind){for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let a of comp[i])for(let c of comp[j])for(let b of list){if(!compatible(0,a[1],b[1],c[1])||!compatible(1,a[2],b[2],c[2]))continue;global[kind]++;for(let t=0;t<2;t++){let key=[a[t+1],b[t+1],c[t+1]].join("|");cells[t].set(key,[a[t+1],b[t+1],c[t+1]])}}}need([[1,...Id]],"G");need(h,"H");return {cells,global}}
return {tiles,ops,first,comp,h,seams,Id,K,sec,compatible,sectorSize,apply,demands,localEdges}}
function reduceCells(x,t,cells){
const n=x.tiles[t].n,I=[1,0,0,0,1,0,0,0,1],Z=[1,0,0,0,-1,0,0,0,-1],mul=(a,b)=>Array.from({length:9},(_,i)=>a[3*(i/3|0)]*b[i%3]+a[3*(i/3|0)+1]*b[3+i%3]+a[3*(i/3|0)+2]*b[6+i%3]),tra=a=>Array.from({length:9},(_,i)=>a[3*(i%3)+(i/3|0)]);
function word(id){let a=x.ops[t].get(id),arr=Array.from({length:n},()=>I);if(a.k==="I")return arr;if(a.k==="K")throw Error("K");let m=Array(9).fill(0),s=a.s+1;if(a.k==="cr")m[3*s]=1;if(a.k==="an")m[s]=1;if(a.k==="n")m[4*s]=1;if(a.k==="flip")m[3*s+3-s]=1;if(a.k==="cr"||a.k==="an")for(let i=0;i<a.i;i++)arr[i]=Z;arr[a.i]=m;if(a.p)arr=arr.map(z=>mul(z,Z));return arr}
const mats=new Map(x.first[t].filter(id=>id!==x.K[t]).map(id=>[id,word(id)]));
function adj(id){let {k,i,s,p}=x.ops[t].get(id);if(k==="I"||k==="K"||k==="n")return[id,1];if(k==="flip")return["flip:"+i+":"+(1-s)+":"+p,1];return[(k==="cr"?"an":"cr")+":"+i+":"+s+":"+p,p?-1:1]}
let reps=new Map,map=[],zero=0;for(let [key,[a,b,c]]of cells){let code,sign=1;if([a,b,c].includes(x.K[t])){let [bb,sg]=adj(b),r=[c,bb,a].join("|");if(r<key){code="K"+r;sign=sg}else code="K"+key}else{let arr=[];let aw=mats.get(a),bw=mats.get(b),cw=mats.get(c);for(let i=0;i<n;i++){let m=mul(tra(aw[i]),mul(bw[i],cw[i])),f=m.find(z=>z);if(!f){arr=null;break}if(f!==1&&f!==-1)throw Error("factor");sign*=f;arr.push(m.map(v=>v*f).join(","))}if(!arr){map.push([key,null,0]);zero++;continue}code=arr.join(";")}
let prev=reps.get(code);if(!prev){prev={key,abc:[a,b,c],sign};reps.set(code,prev)}map.push([key,prev.key,sign*prev.sign])}
return{reps:[...reps.values()],map,zero}}
function prep(){let x=makeO32(),d=x.demands();return{first:x.first,comp:x.comp,h:x.h,ops:x.ops.map(m=>[...m]),seams:x.seams,global:d.global,raw:d.cells.map(m=>[...m.keys()]),red:d.cells.map((m,t)=>reduceCells(x,t,m)),sectors:x.first.map((ids,t)=>ids.map(id=>[id,x.sec(t,id),x.sectorSize(16,...x.sec(t,id))]))}}