function audit(input,old,expected){
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
function F(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b};if(!b)throw Error("zero");let d=gcd(a,b);return[a/d,b/d]}
const A=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],S=(x,y)=>A(x,N(y)),M=(x,y)=>F(x[0]*y[0],x[1]*y[1]),D=(x,y)=>F(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-x[1]*y[0],P=x=>F(...x.split("/")),pow=(x,k)=>F(x[0]**BigInt(k),x[1]**BigInt(k)),str=x=>x.join("/");
const fact=k=>{let x=1n;for(let j=2;j<=k;j++)x*=BigInt(j);return x},Z=F(0),O=F(1),T=10n**12n;
function fl(x){let n=x[0]*T,d=x[1];return n/d-(n<0n&&n%d!==0n?1n:0n)}
const ce=x=>-fl(N(x)),bnds=x=>[String(fl(x)),String(ce(x))];
function eq(x,y,m){if(x!==y)throw Error(m+" "+x+" vs "+y)}
const mon=new Map(input[0].basis.map((p,i)=>[p.join(","),F(input[0].q[i])]));
const plus=(p,q)=>{let z=new Map(p);for(let [k,v] of q)z.set(k,A(z.get(k)||Z,v));return z};
const times=(p,q)=>{let z=new Map;for(let [a,x] of p)for(let[b,y]of q){let k=a.split(",").map((l,i)=>+l + +b.split(",")[i]).join(",");z.set(k,A(z.get(k)||Z,M(x,y)))}return z};
const term=(i,j,k,c=1)=>new Map([[i+","+j+","+k,F(c)]]);
const sc=(p,c)=>new Map([...p].map(([k,v])=>[k,M(v,F(c))]));
function deriv(p,a){let z=new Map;for(let [k,v]of p){let t=k.split(",").map(Number),n=t[a];if(n){t[a]--;z.set(t.join(","),M(v,F(n)))}}return z}
const ds=plus(deriv(mon,0),sc(mon,-3)),du=deriv(mon,1),dt=deriv(mon,2);
const J=plus(term(2,1,0),term(0,1,2,-1)),Gsu=plus(term(1,2,0,2),term(1,0,2,-2)),Gtu=plus(term(2,0,1,2),term(0,2,1,-2)),V=plus(plus(term(1,1,0,-12),term(2,0,0)),term(0,0,2,-1));
let phi2=times(mon,mon),normPoly=times(phi2,J);
let kinetic=times(J,plus(plus(times(ds,ds),times(du,du)),times(dt,dt)));
kinetic=plus(kinetic,plus(times(Gsu,times(ds,du)),times(Gtu,times(dt,du))));
let Hpoly=plus(kinetic,times(V,phi2));
// Independent integration u first at fixed t; t second gives s^n.
function reduce(p){let z=new Map;for(let [k,v] of p){let [i,j,l]=k.split(",").map(Number),n=i+j+l+2;
 let c=M(F(1,j+1),S(F(1,l+1),F(1,j+l+2)));z.set(n,A(z.get(n)||Z,M(v,c)))}return z}
function exactIntegral(p){let z=Z;for(let [n,c]of reduce(p))z=A(z,M(c,F(fact(n),6n**BigInt(n+1))));return z}
let norm=exactIntegral(normPoly),H=exactIntegral(Hpoly),E=D(H,norm);eq(str(norm),old.rows[0].N,"norm");eq(str(H),old.rows[0].H,"H");eq(str(E),old.rows[0].E,"energy");
// Tail recurrence I_n=e^-30 * [5^n/6+n/6*C_(n-1)].
let rawTail=Z,rec=[F(1,6)];for(let k=1;k<=12;k++)rec.push(A(F(5n**BigInt(k),6),M(F(k,6),rec[k-1])));
for(let [n,c] of reduce(normPoly))rawTail=A(rawTail,M(c,rec[n]));
if(rawTail[0]<=0n)throw Error("tail positivity");
let en=O,tm=O;for(let k=1;k<=180;k++){tm=M(tm,F(30,k));en=A(en,tm)}
let tau=D(D(rawTail,en),norm),I=P(expected.ionLower),coreExact=A(E,D(M(A(S(E,I),F(5,2)),tau),S(O,tau))),core=F(ce(coreExact),T);
eq(String(ce(tau)),expected.tailUpperTick,"tau");eq(str(coreExact),expected.coreUpperExact,"IMS exact");eq(String(ce(coreExact)),expected.coreUpperTick,"IMS rounded");
// Bin primitive independent via x^3(10-15x+6x²) and exact endpoints integer tenths.
const primitive=x=>M(pow(x,3),A(F(10),M(x,A(F(-15),M(F(6),x)))));
let last=new Map,res=[],count=0,states=0,ms=0;
for(let row of expected.rows){let l=row.L,R=F(Math.round(row.R*10),10),W=F(Math.round(row.W*10),10);if(C(R,last.get(l)||F(6))<0n)throw Error("support");last.set(l,A(R,W));let vv=0n,totalMass=Z;
function pot(r){return D(S(F(l*(l+1),2),r),pow(r,2))}
for(let i=0;i<256;i++){let a=F(i,256),b=F(i+1,256),mass=S(primitive(b),primitive(a));if(mass[0]<0n)throw Error("mass");
 totalMass=A(totalMass,mass);let v0=pot(A(R,M(W,a))),v1=pot(A(R,M(W,b)));vv+=ce(M(C(v0,v1)>0n?v0:v1,mass))}
eq(str(totalMass),"1/1","mass total");let kin=D(F(5),pow(W,2)),val=A(kin,F(vv,T)),u=A(core,val),margin=S(I,u);
if(margin[0]<=0n)throw Error("strict");
let out={...row,kineticTick:bnds(kin),potentialUpperTick:String(vv),valenceUpperTick:String(ce(val)),totalUpperTick:String(ce(u)),marginLowerTick:String(fl(margin))};
eq(JSON.stringify(out),JSON.stringify(row),"annulus "+l);res.push(out);count++;states+=2*(2*l+1);ms+=2*l+1;}
let norm5=M(F(fact(12)),F(3n**13n)),loss=F(7n**13n,13),pen=D(loss,M(F(2),S(norm5,loss))),v5=A(F(-1,72),pen),U5=A(core,v5),gap5=S(I,U5);
let l5={uncutNorm:str(norm5),lossUpper:str(loss),cutoffCostUpperTick:String(ce(pen)),valenceUpperTick:String(ce(v5)),totalUpperTick:String(ce(U5)),marginLowerTick:String(fl(gap5))};
eq(JSON.stringify(l5),JSON.stringify(expected.L5),"L5");if(gap5[0]<=0n)throw Error("L5");
let l6=A(core,F(-1,98));if(C(l6,I)<=0n)throw Error("L6");eq(String(ce(l6)),expected.L6UncutCalibration.combinedUpperTick,"L6");
return{norm:str(norm),H:str(H),E:str(E),tailUpperTick:String(ce(tau)),coreUpperTick:String(ce(coreExact)),allBins:256*count,annuli:res,L5:l5,L6:expected.L6UncutCalibration,RadialMultiplets:count+1,FixedMS:ms+11,FullStates:states+22};
}
if(typeof require!=='undefined'){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2,5).map(p=>JSON.parse(fs.readFileSync(p)))),null,2));}
