function controls(){
const A=(x,m)=>{if(!x)throw Error(m)},pop=x=>{let n=0;while(x){x&=x-1;n++}return n},out=[];
for(const N of [4,6,8]){let rank=N/2,states=Array.from({length:1<<N},(_,i)=>i).filter(x=>pop(x)===rank),idx=new Map(states.map((x,i)=>[x,i])),E=Array.from({length:N},(_,i)=>[i,(i+1)%N]),moves=0,seamNeg=0,degSum=0;
let M=states.map(()=>new Map());for(let [k,x]of states.entries()){let deg=0,C=0;for(let [i,j]of E){if((x>>i&1)&&(x>>j&1))C++;if(((x>>i)^(x>>j))&1){let from=x>>i&1?i:j,to=from===i?j:i,y=x^(1<<from),sgn=(-1)**(pop(x&((1<<from)-1))+pop(y&((1<<to)-1)));if(i===N-1&&sgn<0)seamNeg++;deg++;moves++;if(i===0||j===0){let dest=idx.get(y^(1<<to));M[dest].set(k,sgn)}}}A(deg===N-2*C,'deg');degSum+=deg}
let mp=(X,Y)=>X.map(row=>{let z=new Map();for(let [j,a]of row)for(let [k,b]of Y[j])z.set(k,(z.get(k)||0)+a*b);return z});let cube=mp(mp(M,M),M);for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++)A((cube[i].get(j)||0)===2*(M[i].get(j)||0),'star cube');A(degSum*4*(N-1)===states.length*2*N*N,'uniform degree');out.push({N,rank,states:states.length,moves,seamNeg,degSum,starCubic:true})}
let filters=[];for(let [p,c,D]of [[0,0,4],[4,0,4],[2,0,4],[2,1,4],[2,2,4],[1,1,4],[3,1,4]]){A(c*c<=p*(D-p),'PSD');let success=2*p*(D-p),weighted=c*c;A(success===0?weighted===0:2*weighted<=success,'filter');filters.push({p,c,D,successNumerator:success,weightedNegativityNumerator:weighted,denominator:D*D,normalizedDefined:success>0})}
return {CAR:out,filters,correlatedCounterexample:{marginalP:"1/2",marginalNegativity:"1/4",filteredWeightedNegativity:"0",independentExpectedLower:"1/16"}}}

console.log(JSON.stringify(controls(),null,2));
