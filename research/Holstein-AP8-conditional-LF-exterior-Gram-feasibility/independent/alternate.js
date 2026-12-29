function audit(author){
const S=10n**50n,T=10n**12n,E=-11965562034400n*T**0n;
const fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d);
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
function R(p,q=1n){if(q<0n){p=-p;q=-q}let g=gcd(p,q);return[p/g,q/g]}
const add=([a,b],[c,d])=>R(a*d+b*c,b*d),neg=([a,b])=>[-a,b],mul=([a,b],[c,d])=>R(a*c,b*d),sub=(a,b)=>add(a,neg(b)),div=([a,b],[c,d])=>R(a*d,b*c);
function sqrt(n){let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(h+l)/2n;if(m*m<=n)l=m;else h=m}return l}
let r=sqrt(2n*S*S),klo=sqrt(16n*S*S+8n*r*S),khi=sqrt(16n*S*S+8n*(r+1n)*S)+1n;
if(klo*10n**12n<=BigInt(author.Klo)*S||khi*10n**12n>=BigInt(author.Khi)*S)throw Error('K bounds');
let term=R(1n),sum=term;for(let j=1n;j<=80n;j++){term=mul(term,R(-9n,2n*j));sum=add(sum,term)}let next=mul(term,R(-9n,162n)),elo=add(sum,next),ehi=sum;
if(elo[0]<=0n||ehi[0]<=0n)throw Error('exp');
const exp=[fl(elo[0]*S,elo[1]),ce(ehi[0]*S,ehi[1])];
let alt=[85,170],images=alt.map(m=>{let out=[];for(let i=0;i<8;i++)for(let step of[-1,1]){let j=(i+step+8)%8;if((m>>i&1)&&!(m>>j&1))out.push(m^(1<<i)^(1<<j))}return out.sort((a,b)=>a-b)});
if(images.some(a=>a.length!==8||new Set(a).size!==8)||images[0].some(x=>images[1].includes(x)))throw Error("images");
let pilots=[];for(let M of[0,1,2,3,4]){let base=BigInt(M+1-9)*S-E*S/T,dlo=base-khi,dhi=base-klo;if(M>=2&&dlo<=0n||M<=1&&dhi>=0n)throw Error('minimum');
if(M===2||M===3){let t=R(1n),p=t;for(let j=1;j<=M;j++){t=mul(t,R(9n,2n*BigInt(j)));p=add(p,t)}let tail=[S-ce(p[0]*exp[1],p[1]),S-fl(p[0]*exp[0],p[1])],diag=-9n*S-E*S/T;
let rayUpper=diag-fl(8n*tail[0]*S,dhi);if(rayUpper>=0n)throw Error('pilot');
let negMargin=fl(-rayUpper*T,S),auth=BigInt(author.pilots.find(x=>x.M===M).negativeMarginFloor);if(negMargin<auth)throw Error('author conservative');
pilots.push({M,dlo:String(dlo),dhi:String(dhi),tail:tail.map(String),negativeMarginFloor:String(negMargin),authorNegativeMarginFloor:String(auth)})}else pilots.push({M,dlo:String(dlo),dhi:String(dhi),scored:false})}
function C(n,k){if(n<k||k<0)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
let cum=0n,rows=[];for(let r=0;r<=16;r++){let id=70n*C(r+7,7),r4=r%4===0?4n*BigInt(r/4+1):0n,r2=r%2===0?30n*C(r/2+3,3):0n,rf=0n;for(let j=0;j<=Math.floor(r/2);j++)rf+=24n*C(j+2,2)*BigInt(r-2*j+1);
let inv=(id+r4+r2+rf)/16n;cum+=inv;let full=70n*C(r+8,8),rel=70n*C(r+7,7),tri=inv*(inv+1n)/2n;let a=author.rows[r];if(inv!==BigInt(a.relativeInv)||cum!==BigInt(a.localInv)||full!==BigInt(a.localExpanded)||rel!==BigInt(a.relativeExpanded)||tri!==BigInt(a.relativeDenseLower))throw Error('dimensions');rows.push({M:r,localInv:String(cum),relativeInv:String(inv),localExpanded:String(full),relativeExpanded:String(rel),tri:String(tri)})}
return {S:String(S),K:[klo,khi].map(String),expNeg:exp.map(String),images,pilots,rows}
}
console.log(JSON.stringify(audit(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));
