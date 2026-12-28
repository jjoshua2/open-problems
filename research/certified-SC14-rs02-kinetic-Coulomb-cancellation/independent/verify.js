function audit(){
const D=10n**14n,S=10n**24n, fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),R=(n,d=1n)=>d<0n?[-n,-d]:[n,d],cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],sub=(a,b)=>R(a[0]*b[1]-a[1]*b[0],a[1]*b[1]),min=a=>a.reduce((x,y)=>cmp(x,y)<=0n?x:y),max=a=>a.reduce((x,y)=>cmp(x,y)>=0n?x:y),tick=(a,i)=>String((i?ce:fl)(a[0]*S,a[1])),ends=a=>[tick(min(a),0),tick(max(a),1)],th=[12n*130773167904650n,12n*130773167904674n],fh=[4n*356313005984226n,4n*356313005993235n];
let out=[];
for(let [name,U,L,L1,L3]of [["current",355676643789027n,355492819450931n,1496530000000000n,149455140921295n],["matchedOldU",355688927058265n,355492819450931n,1496530000000000n,149455140921295n],["historical",355690084040835n,355410000000000n,1496510000000000n,149300000000000n]]){
let c=[[-1n,0n,-4n*L],[1n,0n,4n*U],[-1n,-1n,-2n*L1],[-3n,1n,-18n*L3]], vertices=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let[a,b,h]=c[i],[x,y,k]=c[j],det=a*y-b*x;if(!det)continue;let F=h*y-b*k,t=a*k-h*x;if(det<0n){F=-F;t=-t;det=-det}if(c.some(([a,b,h])=>a*F+b*t>h*det))continue;if(F%det||t%det)throw Error("noninteger intersection");F/=det;t/=det;vertices.push([F,t])}
if(vertices.length!==4)throw Error("polygon");
let a=[],delta=[],b=[],joint=[],t=[],v=[],vertex=[];
for(let [F,T]of vertices){t.push(R(T,D));v.push(R(5n*(F-T),D));let vv=[];for(let hfT of th)for(let hfF of fh){let A=T-hfT,Q=hfF-F,B=A+Q;if(A<=0n||Q<=0n||B<=0n)throw Error("domain");a.push(R(A,D));delta.push(R(Q,D));b.push(R(B,D));let C=R(A,B);joint.push(C);vv.push(C)}vertex.push({F:R(F,D).map(String),t:R(T,D).map(String),bounds:[min(vv),max(vv)].map(x=>x.map(String))})}
let al=min(a),au=max(a),dl=min(delta),du=max(delta),ind=[R(al[0]*du[1],al[0]*du[1]+du[0]*al[1]),R(au[0]*dl[1],au[0]*dl[1]+dl[0]*au[1])],lo=min(joint),hi=max(joint),gain=sub(lo,ind[0]);out.push({name,vertex,t:ends(t),v:ends(v),A:ends(a),Delta:ends(delta),saving:ends(b),joint:ends(joint),independent:ends(ind),gain:tick(gain,0),pass:cmp(lo,R(1n,4n))>=0n,indPass:cmp(ind[0],R(1n,4n))>=0n,gainPass:cmp(gain,R(3n,100n))>=0n})}
return out
}