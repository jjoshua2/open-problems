function alternate(author){
const S=10n**12n,K=5226250000000n,E=-11965562034400n;
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a}
function red(p,q){if(q<0n){p=-p;q=-q}let g=gcd(p,q);return[p/g,q/g]}
function ceil(a,b){if(b<=0n)throw Error('denom');return a>=0n?(a+b-1n)/b:a/b}
let start=40n*S-K-E,p=start,q=S,exact=[],u=start,ceilRows=[];
for(let r=40;r>=0;r--){if(r<40){let z=BigInt(r)*S-K-E;[p,q]=red(z*p-9n*BigInt(r+1)*q*S,S*p);u=ceil(z*u-9n*BigInt(r+1)*S*S,u)}
let tick=ceil(p*S,q);if(tick>u)throw Error('upper');exact.push({r,num:String(p),den:String(q),up12:String(tick)});ceilRows.push([r,String(u)]);if(p<=0n)break}
if(JSON.stringify(ceilRows)!==JSON.stringify(author.reserves))throw Error('ceil replay');
if(exact.at(-1).r!==14||BigInt(exact.at(-1).num)>=0n)throw Error('first stop');
let C=(n,k)=>{if(k<0||n<k)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
let fixedMasks=0,hops=0,seam=0;
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)for(let d=c+1;d<8;d++){let occ=[a,b,c,d];fixedMasks++;for(let v of occ)for(let step of[-1,1]){let w=(v+step+8)%8;if(occ.includes(w))continue;let i=occ.indexOf(v),after=occ.filter(x=>x!==v),j=after.filter(x=>x<w).length,wrap=Math.abs(v-w)===7;if((i+j+(wrap?1:0))%2)throw Error('CAR');hops++;if(wrap)seam++}}
let cum=0n,rows=[];
for(let r=0;r<=16;r++){let id=70n*C(r+7,7),rot4=r%4===0?4n*BigInt(r/4+1):0n,twos=r%2===0?30n*C(r/2+3,3):0n,refl=0n;for(let j=0;j<=Math.floor(r/2);j++)refl+=24n*C(j+2,2)*BigInt(r-2*j+1);let top=(id+rot4+twos+refl);if(top%16n)throw Error('Burnside');top/=16n;cum+=top;rows.push({M:r,top:String(top),all:String(cum),expanded:String(70n*C(r+8,8)),expandedTop:String(70n*C(r+7,7)),relativeExpanded:String(70n*C(r+7,7))})}
if(JSON.stringify(rows)!==JSON.stringify(author.rows)||fixedMasks!==author.masks||hops!==author.hops||seam!==author.seam)throw Error('counts');
const sqrt2lower=1414213500000n;if(sqrt2lower**2n>=2n*S*S||K*K>=16n*S*S+8n*sqrt2lower*S)throw Error('K');
return {fixedMasks,hops,seam,exact,ceilRows,rows,firstCapExceed:rows.find(x=>BigInt(x.all)>250000n).M,minimumNotRuledOut:14,cardBound:String(ceil(BigInt(rows[14].expanded),16n)),KLower:String(K),sqrt2lower:String(sqrt2lower)}
}
console.log(JSON.stringify(alternate(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));
