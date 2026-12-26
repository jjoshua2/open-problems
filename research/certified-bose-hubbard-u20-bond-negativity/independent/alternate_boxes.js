function altPPT(inp,orig){
const S=10n**36n,units=10n**6n,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,floor=(a,b)=>-ceil(-a,b),min=(a,b)=>a<b?a:b;
function rt(x){let a=0n,b=1n;while(b*b<x)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m<x)a=m;else b=m}return x===0n?0n:b}
function parse(s){let [a,b='1']=s.split('/').map(BigInt);return BigInt(a)*S/BigInt(b)}
function box(U,D,E,V){let Q=[[0n,D,0n,S,0]],n=0,leaves=0,maxdep=0,gap=null;while(Q.length){let [l,h,x,y,k]=Q.pop();n++;maxdep=Math.max(maxdep,k);if(l*(2n*S+x)>2n*S*D)continue;h=min(h,ceil(2n*S*D,2n*S+x));if(h<l)continue;
let cc=U-12n*S+floor((U+4n*S)*x,2n*S)-8n*rt(ceil(3n*y*(2n*S-y),4n));
let a=h+V,b=ceil(h*(S-x),S)+V,ab=a*b,den=S*S+(a+b)*S-ab;if(a>=S||b>=S||den<=0n)throw Error('domain');let ss=ceil(ab*S,den);if(9n*ss>2n*S)throw Error('s domain');
let bound=floor((cc<0n?h:l)*cc,S)+12n*ss-8n*rt(2n*ss*S);
if(bound>E){leaves++;let v=bound-E;gap=gap===null?v:min(gap,v);continue}
if(k>=40||n>250000)return{pass:false,n,maxdep,bound:String(bound),at:[l,h,x,y].map(String)};
if(k%2===0){let m=(l+h)/2n;if(m===l||m===h)throw Error('p split');Q.push([m,h,x,y,k+1],[l,m,x,y,k+1]);}else{let m=(x+y)/2n;if(m===x||m===y)throw Error('x split');Q.push([l,h,m,y,k+1],[l,h,x,m,k+1]);}
}return{pass:true,n,leaves,maxdep,gap:String(gap)};}
let main=[];for(let i=0;i<orig.main.length;i++){let x=orig.entropy[i],D=BigInt(x.d)*units,E=BigInt(x.e)*units,all=orig.main[i].certs.map(y=>({nu:y.nu,...box(20n*S,D,E,BigInt(y.nu)*S/1000n)}));for(let j=0;j<all.length;j++)if(orig.main[i].certs[j].pass&&!all[j].pass)throw Error('alternate fails selected '+i+' '+j);main.push({T:x.T,all,selected:all.filter(y=>y.pass).at(-1)?.nu??null})}
let heldout=[];for(let z of orig.heldout){let all=z.thermal.map(x=>({T:x.T,...box(parse(z.anchor.U),BigInt(x.d)*units,BigInt(x.e)*units,0n)}));heldout.push({id:z.anchor.id,all})}return{main,heldout};}