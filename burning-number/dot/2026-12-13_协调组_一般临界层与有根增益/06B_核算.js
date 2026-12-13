function check06B(){
"use strict";
function ok(c){if(!c)throw new Error("check06B failed: "+new Error().stack)}
let state=27023955;
function rand(n){state ^= state<<13;state ^= state>>>17;state ^= state<<5;return (state>>>0)%n}
const rep={smallArith:0,overflowBudget:0,largePacket:0,treeCases:0,pairs:0,nearCases:0,nearPairs:0,bridgePairs:0,sharedVertexCases:0,priceStrict:0,secondCells:0};
for(let m=3;m<=100;m++){
 for(let t=2;t<m;t++){
  const q=m-t,R=(m+1)**2;
  for(let e=0;e<q;e++)for(let z=0;z<=1;z++){
   const d=m-e-2,s=R-d, lo=q*(q+1)/2, hi=q*(m+e-2)-q*(q-1)/2;
   ok(d>=t-1&&hi>=lo);
   let K=m*m-q*q/2+1.5*q-3+z-(t+1)*e;
   const cases=new Set([lo,hi,Math.floor((lo+hi)/2)]);
   for(const J of [s,s+1, Math.ceil((R+2+2*d)*(t+1)/2)])for(let a=-1;a<=1;a++) cases.add(J-K+a);
   for(const sig of cases)if(sig>=lo&&sig<=hi){
    const n=(t+1)*R+sig+q*t+t+q*(q+1)/2+z;
    const J=n-1-(t+1)*s,W=2*sig+q+z;
    ok(J===K+sig && J<2*m*m && 2*m*m<2*s);
    ok(W===2*J-2*m*m+q*(q-2)+6-z+2*(t+1)*e);
    ok((t+1)*(2*R+W+1)-2*(n-1)>=2+(t-1)*(q*q-1+z));
    const om=Math.max(0,Math.floor(2*J/(t+1))-2*d);
    ok(om<=W);rep.smallArith++;
    if(om>R+1){
     ok(t===2&&W>3*R-m*m+5-z);rep.largePacket++;
     const G=Math.max(2*(m+e-2),2*R-2-W);
     ok(m*m-1+z+G<=R+2+2*e);
    }
    if(J>s){
     ok(om>0&&W-om-(J-s)>2*(m+e-2));rep.overflowBudget++;
     const C=2*t*R+(t+1)*(-2*m*m+q*(q-2)+5+2*(t+1)*e-2*(m+e-2))+2*d;
     ok(C===(t-2)*((q-2)**2+7)+(q-5)**2+2+2*e*(t*t+t-1) && C>0);
    }
   }
  }
 }
}
function tree(edges,mark,s){
 const n=edges.length+1,V=Array.from({length:n},(_,i)=>i),adj=V.map(()=>[]);
 for(const [a,b] of edges){adj[a].push(b);adj[b].push(a)}
 const D=[],parent=[];
 for(const x of V){
  D[x]=[...V].fill(-1);parent[x]=[...V].fill(-1);
  D[x][x]=0;let L=[x];for(const y of L)for(const z of adj[y])if(D[x][z]<0){D[x][z]=1+D[x][y];parent[x][z]=y;L.push(z)}
  ok(L.length===n);
 }
 const path=(x,y)=>{let a=[y];while(x!==y){y=parent[x][y];a.push(y)}return a.reverse()};
 if(!mark){
  const order=V.slice();for(let i=n-1;i>0;i--){let j=rand(i+1);[order[i],order[j]]=[order[j],order[i]]}
  let diameter=0;for(const x of V)for(const y of V)diameter=Math.max(diameter,D[x][y]);
  s=1+rand(Math.max(1,Math.floor(diameter/3)));
  mark=[];for(const x of order)if(mark.length<10&&mark.every(y=>D[x][y]>2*s))mark.push(x);
 }
 if(mark.length<3)return;
 const J=n-1-s*mark.length;ok(J>=0);
 rep.treeCases++;if(J<=2*s)rep.nearCases++;
 if(mark.some(x=>adj[x].length>1))rep.sharedVertexCases++;
 let K=new Set([mark[0]]);for(const y of mark)for(const x of path(mark[0],y))K.add(x);
 const records=[];
 for(const x of K)for(const a of adj[x])if(!K.has(a)){
  const Q=[a];for(const y of Q)for(const z of adj[y])if(z!==parent[x][y])Q.push(z);
  const chosen=mark.filter(y=>D[x][y]<=s);ok(chosen.length<=1);
  const neighbors=adj[x].filter(y=>K.has(y));ok(neighbors.length>0);
  records.push({x,vertices:Q,tip:chosen[0],to:chosen.length?null:neighbors[rand(neighbors.length)]});
 }
 ok(K.size-1+records.reduce((a,c)=>a+c.vertices.length,0)===n-1);
 let best=Infinity;
 for(const a of mark)for(const b of mark)if(a<b){
  rep.pairs++;if(J<=2*s)rep.nearPairs++;
  const P=path(a,b),aset=new Set(P);
  ok(P.length>=2*s+2);
  let cost=P.length-1,coverage=new Set(P);
  for(const u of records){
    const paid=u.to===null ? u.tip===a||u.tip===b : aset.has(u.x)&&aset.has(u.to);
    if(!paid)continue;cost+=u.vertices.length;
    if(aset.has(u.x))for(const y of u.vertices)coverage.add(y);
  }
  ok(coverage.size-1<=cost);if(coverage.size-1<cost)rep.priceStrict++;
  best=Math.min(best,cost);
  const others=mark.filter(x=>x!==a&&x!==b);
  const code=(x,y)=>Math.min(x,y)*n+Math.max(x,y);
  const cut=new Set();for(let i=0;i<s;i++){cut.add(code(P[i],P[i+1]));cut.add(code(P[P.length-1-i],P[P.length-2-i]))}
  ok(cut.size===2*s);
  let used=new Set(),cells=0,extra=0,second=0;
  for(const x of V)if(!used.has(x)){
   const L=[x];used.add(x);
   for(const y of L)for(const z of adj[y])if(!used.has(z)&&!cut.has(code(y,z))){L.push(z);used.add(z)}
   const Y=others.filter(y=>L.includes(y));
   if(!Y.length){for(const y of L)ok(coverage.has(y));if(L.includes(P[s]))rep.bridgePairs++;continue}
   const owners=new Map();
   for(const y of L){
    let owner=Y[0];for(const z of Y)if(D[y][z]<D[y][owner])owner=z;owners.set(y,owner);
   }
   for(const y of Y){
    const fl=L.filter(x=>owners.get(x)===y);
    for(const w of fl)if(w!==y)ok(owners.get(parent[y][w])===y);
    const eta=fl.length-1-s;ok(eta>=0);extra+=eta;if(eta>s)second++;cells++;
   }
  }
  ok(cells===mark.length-2&&extra<=J);
  if(J<=2*s){ok(second<=1);rep.secondCells+=second}
 }
 ok(best*mark.length<=2*(n-1));
}
for(let i=0;i<3200;i++){
 const n=5+rand(85),edges=[];
 for(let j=1;j<n;j++)edges.push([j,(rand(10)<(i%10)?j-1:rand(j))]);
 tree(edges);
}
for(let i=0;i<2800;i++){
 const s=1+rand(11),b=3+rand(6),edges=[],mark=[];
 let n=1;
 function arc(p,l){for(let j=0;j<l;j++){edges.push([p,n]);p=n++}return p}
 const short=rand(s+1),extra=rand(2*s+3);
 for(let j=0;j<b;j++)mark.push(arc(0,j===0?s-short:s+1+short));
 for(let j=0;j<extra;j++)arc(rand(n),1);
 tree(edges,mark,s);
}
return rep;
}
console.log(JSON.stringify(check06B(),null,2));
