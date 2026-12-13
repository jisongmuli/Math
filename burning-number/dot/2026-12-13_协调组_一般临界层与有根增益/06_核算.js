'use strict';
// Numerical cross-check for the two-trillion conditional threshold.
// Usage: node 06_核算.js "path/to/01AW_certificate.json"
// No modification of the input. Numerical inequalities do not replace proofs.
const fs=require("node:fs"),crypto=require("node:crypto");
if(!process.argv[2]) throw Error("Specify the path to 01AW_certificate.json");
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash("sha256").update(raw).digest("hex")!=="760e7e7ad0a608a790a35875622e37a1355890291f8dc574aff716a389974b36")throw Error("unexpected certificate hash");
function audit(rows){
const assert=(ok,label)=>{if(!ok)throw Error(label||'bound')};
const verify=(function verify(rows,eps=2232,wind=3240){const K=72000;let N=0,T=0,W=Infinity,S=Infinity,failed=0,crit=[],seen=new Set;
function chk(x){if(!x)throw Error("bad");}
let z=()=>Array(10).fill(0),unit=(i,j=1)=>{let x=z();x[i]=j;return x},add=(...a)=>a.reduce((x,y)=>x.map((v,i)=>v+y[i]),z()),minus=(x,y)=>x.map((v,i)=>v-y[i]),mr=(j,t=1,e=3)=>add(unit(0,K+j*K/3),unit(t),unit(e+j));
for(let [type,h,l,plans] of rows){
let key=[type,h,l].join('.');chk(!seen.has(key)&&Number.isInteger(h)&&Number.isInteger(l)&&0<=h&&h<({X:20,N:12,J:12,F:1})[type]&&0<=l&&l<3&&plans.length==4);seen.add(key);
let low=[0,wind],box=[[1,1],("NJ".includes(type))?[2000*h,2000*h+2000]:low,low,...Array(6).fill([-eps,eps]),[7200*h,7200*h+7200]];
let min=x=>x.reduce((s,v,i)=>s+v*box[i][+(v<0)],0),old=[0,1,2].map(j=>mr(j)),stay=old.filter((r,j)=>j!=l).concat(old.map(r=>minus(unit(0,2*K),r))),tails=[],L;
for(let [j,o]of plans){chk(Number.isInteger(j)&&j>=0&&j<3&&(type!='F'||!j));let x=(type=='F'?[]:[mr(j,type=='J'?2:1,6)]).concat(stay);if(type=='X')x.push(unit(9));chk(o.split('').sort().join('')=='0123456'.slice(0,x.length));L=x.length-(type=='F');W=Math.min(W,min(x[+o[0]]));let y=z();for(let i=1;i<=L;i++){y=add(y,x[+o[i-1]]);tails.push([y,i])}N++}
let R=tails.map(([x,i])=>tails.map(([y,j])=>min(minus(x,y))/Math.min(i,L-j+2)));
for(let a=0;a<tails.length;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++){T++;let m=Math.max(R[a][b],R[a][c],R[b][a],R[b][c],R[c][a],R[c][b]);if(m<S){S=m;crit=[key,a,b,c]}if(m<4500)failed++}}
chk(seen.size==135);return{rows:seen.size,plans:N,triples:T,first:W/K,separation:S/K,reciprocal:2*K/S,failed,crit}});
const aw=verify(rows);
assert(aw.rows===135&&aw.plans===540&&aw.triples===343968&&aw.failed===0&&aw.first>=.943&&aw.separation>=1/16,'AW');
const E0=4.46e-6, k0=2e12+1, E=E0+1/k0;
assert(2*E0<.003**2);
const d0=534572,t= Math.log2(d0)+1;
assert(.1875/.999985*(1+(t+1)/d0)<.1876);
assert(4/3+5+2+4*t/d0<8.334);
assert(1/.378+.1876/.37799+8.334*.378+1/Math.sqrt(k0)<6.30);
assert(6.30/Math.sqrt(k0)<E0);
assert(1.81*31+1.42*15-46/16>74.5);
assert(.095-31/1400>2/32&&.09-15/1400>2/32);
assert((41+7*1400/k0)/1400<.031&&36.667/1400<.031);
assert(.943-.69-6/32>2/32);
const sparseRows=[];
for(const [prev,A,l,i,next] of [
[.0024,.284,.291,0,31.792],[32*E0,.075,.083,4,5.259],
[5.4*E0,.035,.043,10,3.332],[3.35*E0,.029,.037,11,3.103]]){
let d=2*Math.sqrt(prev), dl=2.001*E0*801;
assert(A-2.814*d>dl&&A+1.408*d<1-E0);
assert(1-(.997-A)*(.995-2.001*E0)<l);
const g=j=>.985-(1+2*j)*l;
let r=2;
if(i===0)r+=12.006/(.985-2*l);
else{
assert(g(i)>0);
r+=4.002/(i*g(1))+(2.001/g(1)-2)/(i*i);
for(let j=2;j<=i;j++)r+=(2.001/g(j)-2)*(1/((j-1)**2)-1/(j*j))
}
assert(r<next);
sparseRows.push({delta:d,net:A-2.814*d,volumeBound:dl,Uratio:r});
}
const d=2*Math.sqrt(3.14*E0),a=.03124,A=.05,b=.93;
const gain=[a-2.237*d-2*3.14*E0/(A-a), a-3.237*d/2, a-3.237*d/7-3*A/b*(2*a+3.237*d)];
assert(Math.min(...gain)>.01299&&.01299*(1/1400-1/k0)>2.001*E0);
assert(b+A+1.62*d<1-E0);
const midRows=[];
const M=s=>(1-s*s)/(1-E0-s);
assert(M(.997)<2&&M(.599)<1.600&&M(.901)<1.9011&&M(.352)<1.353);
for(const [B,u,ds] of [[20,.0024,.18],[70,.0081,.44],[400,.0484,.65],[970,.105625,0]]){
let D=2.001*E0*(2*B+1),U=2*E0+(5.8022+4*D)*D;
assert(U<u);
if(ds>0){
let r=1-Math.sqrt(5)*ds/2,H=2.2+86*D;
let Z=x=>r*x+r*r/4*(B-x)-D-2.02*Math.max(1,x)-101*E0*(2*B+1)/(1-E0)**2;
assert(Z(0)>0&&Z(H)>0&&2+43*D<2.491);
midRows.push({B,U,Z0:Z(0),ZH:Z(H)});
}else{
let h=2.3/B+40*2.001*E0,branch=(2.001*E0+2.02*h+101*E0/(1-E0)**2)/(1-h);
assert(2+20*D<2.625&&h<.002729&&branch<.006);
midRows.push({B,U,h,branch});
}}
const denseRows=[];
for(const [J,p,a0,t,h,l,F,L,C,out] of [[.032,7,.16,.84,181,15,134.11,.9971,290,.0027],
[.0027,4,.254,.957,51,10,65.17,.999,144,.00068],
[.00068,4,.2508,.982,42,10,58.40,.999,130,.001]]){
let v=t-a0,u=1-a0-.0001,m=s=>1+J/(1-E0-s),A=3*v*p*2.001/(2*v-m(t)),H0=v*v/(2*v-m(t)),P=2*l/(l-1);
let f=(P-2*u)*h+3*2.001*p*u+l+.001,z=1-(2+h+P*h/u+2.001)*E;
assert(m(1-(p-2)*a0/2)<p*a0&&A<h&&H0<h&&m(t)<2*v);
assert(f<F&&z>L&&(3.1*2.001+2.1*F)/L<C);
assert(C*E/2.10<.00062&&(C+3.2)*E<out);
denseRows.push({J,A,H0,f,z,C,output:(C+3.2)*E});
}
assert(1.00124/(1-E0-.0031)<1.0044);
assert(2.474*.00124+4.563*E0<.00310);
assert(2.020*.00124+4.014*E0<.00254);
assert(2.682*133.2+1.67<359&&359*610*E<.977);
assert(200000*3000**2<k0&&67*5000**2/(k0-1)<1);
assert(2*Math.ceil(Math.log(5*k0)/Math.log(1.5))+4<1e-6*(k0-1)/2200);
return {aw,sparseRows,gain,midRows,denseRows,critical:359*610*E,status:"PASS"};
}
console.log(JSON.stringify(audit(JSON.parse(raw.toString("utf8"))),null,2));
