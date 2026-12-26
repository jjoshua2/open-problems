const N=64,edges=[];for(let i=0;i<N;i++){let x=i%8,y=i>>3;edges.push([i,((x+1)%8)+8*y],[i,x+8*((y+1)%8)])}
const bits=Array.from({length:64},(_,i)=>1n<<BigInt(i));const ee=edges.map(([i,j])=>[bits[i],bits[j],bits[i]|bits[j]]);
function windows(a,b){let sets=new Map;for(let [w,d]of [[a,b],[b,a]])for(let x=0;x<8;x++)for(let y=0;y<8;y++){let s=[];for(let i=0;i<w;i++)for(let j=0;j<d;j++)s.push((x+i)%8+8*((y+j)%8));let z=s.reduce((p,i)=>p|bits[i],0n);sets.set(z,s.map(i=>bits[i]))}return sets}
function choose(s,k,f){function rec(i,m,j){if(j===0){f(m);return}for(let l=i;l<=s.length-j;l++)rec(l+1,m|s[l],j-1)}rec(0,0n,k)}
function add(P,h,a,b,k=h){for(let [z,s]of windows(a,b)){let outside=bits.filter(b=>!(z&b));for(let j=k;j<=Math.min(h,s.length);j++)choose(s,j,m=>choose(outside,h-j,o=>P.add(m|o)))}} 
function calc(h,fams){let P=new Set;for(let fam of fams)add(P,h,...fam);let Q=new Map;let minA=128,maxA=0,maxI=0,maxD=0,Lint=100000,B=0;const Jn=h===8?2:1; for(let m of P){let A=0,I=0,D=0;for(let [a,b,z]of ee){let w=m&z;if(w===z){A++;continue}if(!w)continue;let next=m^z;if(P.has(next))I++;else{D++;Q.set(next,(Q.get(next)||0)+1)}}minA=Math.min(minA,A);maxA=Math.max(maxA,A);maxI=Math.max(maxI,I);maxD=Math.max(maxD,D);Lint=Math.min(Lint,-20*I-Jn*(320-9*h+2*A))}let maxQ=0;for(let v of Q.values())maxQ=Math.max(maxQ,v);
for(let m of P){let r=0;for(let [a,b,z]of ee){let w=m&z;if(w&&w!==z)r+=Q.get(m^z)||0}B=Math.max(B,r)}return {h,fams,P:P.size,Q:Q.size,minA,maxA,maxI,maxD,maxQ,Lint,B}}

const cfg=[[8,[[1,8]]],[8,[[2,4]]],[8,[[3,3]]],[8,[[2,5]]],[8,[[1,8],[2,4],[3,3],[2,5]]],[8,[[2,4,7]]],[14,[[2,7]]],[14,[[2,8]]],[14,[[3,5]]],[14,[[4,4]]],[14,[[2,8],[3,5],[4,4]]],[14,[[2,7,13]]]];
const U={"8":"-3124229271273666719766593551902432697093468121/87605614307226010198493936354806853734615875","14":"-669343951241474188371074371500882859532047242959173261724379339361739355964865348601416526222033760428186354904048252437348060793749309464111/18223210463737967497806285783592992357483327932694153958059011774058188029686693683923831048252714320336414607130883139247729799158359959633"};
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a}
function frac(a,b){let g=gcd(a,b);return (a/g)+"/"+(b/g)}
function cap(row){const [un,ud]=U[row.h].split("/").map(BigInt); const d=BigInt(row.Lint)*ud-20n*un, denom=20n*ud; const B=BigInt(row.B);row.floor=frac(BigInt(row.Lint),20n);row.gap=frac(d,denom);row.anchor=U[row.h];if(d<=0n){row.cap="1";row.strict=false;return row}
let a=B*denom*denom,b=a+d*d;row.cap=frac(a,b);row.cap_outward_1e9=((a*1000000000n+b-1n)/b).toString();row.strict=a<b;return row}
const rows=cfg.map(([h,f])=>cap(calc(h,f)));console.log(JSON.stringify(rows,null,2));
