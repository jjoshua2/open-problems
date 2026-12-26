function screen(D,old,C,m=2){
const h=Number(D.unit)/m,pi=Math.PI,n=3/(4*pi),b=.999524754,N=D.shells.at(-1)*m,F=D.F.map(m=>m.map(a=>a.map(v=>v.map(x=>x/1e6)))),mix=C.map(x=>x.map(r=>r.map(x=>x/1e6))),cuts0=[184,204,204].map(x=>x*Number(D.unit)),cuts1=[184,200,160].map(x=>x*Number(D.unit)),fields=[];
for(let i=0;i<N;i++){let x=(i+.5)/m,k=D.shells.findLastIndex(a=>a<=x),u=(x-D.shells[k])/(D.shells[k+1]-D.shells[k]);fields.push(F.map((v,a)=>v.map((w,j)=>w.map(z=>(z[k]*(1-u)+z[k+1]*u)*(a===0?old.norm[j]:b))).flat()))}
const J=(s,t,Q)=>(Math.max(0,(s+t)**2-Q*Q)-Math.max(0,(s-t)**2-Q*Q))/2;
let gain=0,tot=0,loss=0,oldK=0,newK=0,rows=[];for(let i=0;i<N;i++){let s=(i+.5)*h,fs=fields[i],o=0,v=0;for(let j=0;j<N;j++){let t=(j+.5)*h,ft=fields[j];for(let r=0;r<3;r++){let a0=0,a1=0;for(let a=0;a<3;a++)for(let b=0;b<3;b++){let x=fs[0][3*r+a]*ft[2][3*r+b]-fs[2][3*r+a]*ft[0][3*r+b];if(a===b)a0+=x;a1+=mix[r][a][b]*x}o+=t*a0*a0*J(s,t,cuts0[r]);v+=t*a1*a1*J(s,t,cuts1[r]);}}o*=h/(2*pi*pi);v*=h/(4*pi*pi);let y=old.Y.length===N?old.Y[i]:(old.Y[2*i]+old.Y[2*i+1])/2,dr=v-o;tot+=h*s*dr;loss+=h*s*(Math.max(0,y+dr)-Math.max(0,y));oldK+=h*s*o;newK+=h*s*v;rows.push([s,y,dr])}
gain=2/n*(tot/2-loss)/(2*pi*pi);return {m,N,gain,tot,loss,oldK,newK,rows};
}
module.exports=screen;