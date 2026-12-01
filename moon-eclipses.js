/* Moon & eclipses, Sun–Moon distances, and ISS models for moon-eclipses.html. Uses three.js, Astronomy Engine and satellite.js (all MIT). */
(function(){"use strict";
if(!window.THREE||!THREE.OrbitControls)return;
const D2R=Math.PI/180,IST=5.5*3600000;
const norm=a=>(a%360+360)%360;
const jd=ms=>ms/86400000+2440587.5;
const gmst=ms=>norm(280.46061837+360.98564736629*(jd(ms)-2451545));
const ayan=ms=>23.853+(jd(ms)-2451545)/365.25*0.013969;
const oblq=ms=>23.4393-0.013*(jd(ms)-2451545)/36525;
function sun(ms){const T=(jd(ms)-2451545)/36525;const L0=280.46646+36000.76983*T,M=(357.52911+35999.05029*T)*D2R;
 const C=(1.914602-0.004817*T)*Math.sin(M)+0.019993*Math.sin(2*M)+0.000289*Math.sin(3*M);const e=0.016708634;const nu=M+C*D2R;
 const R=1.000001018*(1-e*e)/(1+e*Math.cos(nu));return{lon:norm(L0+C-0.00569),R};}
function moon(ms){const T=(jd(ms)-2451545)/36525,r=D2R,s=Math.sin,c=Math.cos;
 const Lp=218.3164477+481267.88123421*T,D=(297.8501921+445267.1114034*T)*r,M=(357.5291092+35999.0502909*T)*r,Mp=(134.9633964+477198.8675055*T)*r,F=(93.2720950+483202.0175233*T)*r,E=1-0.002516*T;
 const lon=Lp+6.288774*s(Mp)+1.274027*s(2*D-Mp)+0.658314*s(2*D)+0.213618*s(2*Mp)-0.185116*E*s(M)-0.114332*s(2*F)+0.058793*s(2*D-2*Mp)+0.057066*E*s(2*D-M-Mp)+0.053322*s(2*D+Mp)+0.045758*E*s(2*D-M)-0.040923*E*s(M-Mp)-0.034720*s(D)-0.030383*E*s(M+Mp)+0.015327*s(2*D-2*F)-0.012528*s(Mp+2*F)+0.010980*s(Mp-2*F)+0.010675*s(4*D-Mp)+0.010034*s(3*Mp)+0.008548*s(4*D-2*Mp)-0.007888*E*s(2*D+M-Mp)-0.006766*E*s(2*D+M)-0.005163*s(D-Mp);
 const lat=5.128122*s(F)+0.280602*s(Mp+F)+0.277693*s(Mp-F)+0.173237*s(2*D-F)+0.055413*s(2*D-Mp+F)+0.046271*s(2*D-Mp-F)+0.032573*s(2*D+F)+0.017198*s(2*Mp+F)+0.009266*s(2*D+Mp-F)+0.008822*s(2*Mp-F)+0.008216*E*s(2*D-M-F)+0.004324*s(2*D-2*Mp-F)+0.0042*s(2*D+F+Mp);
 const dist=385000.56-20905.355*c(Mp)-3699.111*c(2*D-Mp)-2955.968*c(2*D)-569.925*c(2*Mp)+48.888*E*c(M)-3.149*c(2*F)+246.158*c(2*D-2*Mp)-152.138*E*c(2*D-M-Mp)-170.733*c(2*D+Mp)-204.586*E*c(2*D-M)-129.62*E*c(M-Mp)+108.743*c(D)+104.755*E*c(M+Mp);
 return{lon:norm(lon),lat,dist,node:norm(125.0445479-1934.1362891*T)};}
const elong=ms=>norm(moon(ms).lon-sun(ms).lon);
// equatorial unit vector (x to equinox, y to RA 90, z north) from ecliptic lon/lat
function eclToEq(l,b,eps){l*=D2R;b*=D2R;eps*=D2R;const x=Math.cos(b)*Math.cos(l),y=Math.cos(b)*Math.sin(l),z=Math.sin(b);return[x,y*Math.cos(eps)-z*Math.sin(eps),y*Math.sin(eps)+z*Math.cos(eps)];}
function altAt(v,ms,lat,lon){const th=(gmst(ms)+lon)*D2R,ph=lat*D2R;const up=[Math.cos(ph)*Math.cos(th),Math.cos(ph)*Math.sin(th),Math.sin(ph)];const n=Math.hypot(...v);return Math.asin((v[0]*up[0]+v[1]*up[1]+v[2]*up[2])/n)/D2R;}
function topoSep(ms,lat,lon){const S=sun(ms),Mo=moon(ms),ep=oblq(ms);const su=eclToEq(S.lon,0,ep).map(q=>q*S.R*149597870.7),mu=eclToEq(Mo.lon,Mo.lat,ep).map(q=>q*Mo.dist);
 const th=(gmst(ms)+lon)*D2R,ph=lat*D2R,o=[6378.14*Math.cos(ph)*Math.cos(th),6378.14*Math.cos(ph)*Math.sin(th),6378.14*Math.sin(ph)];
 const a=su.map((q,i)=>q-o[i]),b=mu.map((q,i)=>q-o[i]);const na=Math.hypot(...a),nb=Math.hypot(...b);
 const sep=Math.acos(Math.min(1,(a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/na/nb))/D2R;const sunAlt=Math.asin((a[0]*o[0]+a[1]*o[1]+a[2]*o[2])/na/6378.14)/D2R;
 return{sep,sunAlt,sm:Math.asin(1737.4/nb)/D2R,ss:0.26656/S.R};}
function syzygy(ms,target){for(let i=0;i<8;i++){let d=norm(elong(ms)-target);if(d>180)d-=360;ms-=d/12.19*86400000;}return ms;}
function eclipses(from,days,lat=18.52,lon=73.86){const out=[];let prev=elong(from);
 for(let t=from+86400000;t<from+days*86400000;t+=86400000){const e=elong(t);
  for(const tg of [0,180]){const a=norm(prev-tg),b=norm(e-tg);if(a>300&&b<60){const ms=syzygy(t,tg);const S=sun(ms),Mo=moon(ms);
   const pm=Math.asin(6378.14/Mo.dist)/D2R,sm=Math.asin(1737.4/Mo.dist)/D2R,ps=8.794/3600/S.R,ss=0.26656/S.R,g=Math.abs(Mo.lat)*0.9962;
   const near=(norm(Mo.lon-Mo.node+90)<180)?"rahu":"ketu";let type=null,vis=null;
   if(tg===180){const ru=1.02*(0.99834*pm-ss+ps),rp=1.02*(0.99834*pm+ss+ps);
    type=g<ru-sm?"lunar-total":g<ru+sm?"lunar-partial":g<rp+sm?"lunar-penumbral":null;
    if(type){const v=eclToEq(Mo.lon,Mo.lat,oblq(ms));vis=altAt(v,ms,lat,lon)>0;}}
   else{if(g<pm-ps+sm+ss){type=g<pm-ps?(sm>ss?"solar-total":"solar-annular"):"solar-partial";
    let best=99;for(let k=-48;k<=48;k++){const q=topoSep(ms+k*300000,lat,lon);if(q.sunAlt>0&&q.sep<q.sm+q.ss)best=Math.min(best,q.sep);}vis=best<99;}}
   if(type)out.push({ms,type,near,vis,g});}}
  prev=e;}
 return out;}



const $=s=>document.querySelector(s);
const LAT=18.52,LON=73.86;
const RAS=[["मेष","Mesha"],["वृषभ","Vrishabha"],["मिथुन","Mithuna"],["कर्क","Karka"],["सिंह","Simha"],["कन्या","Kanya"],["तूळ","Tula"],["वृश्चिक","Vrishchika"],["धनु","Dhanu"],["मकर","Makara"],["कुंभ","Kumbha"],["मीन","Meena"]];
const NAK=["अश्विनी","भरणी","कृत्तिका","रोहिणी","मृग","आर्द्रा","पुनर्वसू","पुष्य","आश्लेषा","मघा","पूर्वा","उत्तरा","हस्त","चित्रा","स्वाती","विशाखा","अनुराधा","ज्येष्ठा","मूळ","पूर्वाषाढा","उत्तराषाढा","श्रवण","धनिष्ठा","शततारका","पूर्वा भाद्रपदा","उत्तरा भाद्रपदा","रेवती"];
const TITHI=["प्रतिपदा","द्वितीया","तृतीया","चतुर्थी","पंचमी","षष्ठी","सप्तमी","अष्टमी","नवमी","दशमी","एकादशी","द्वादशी","त्रयोदशी","चतुर्दशी"];
const rasOf=l=>RAS[Math.floor(norm(l)/30)];
const dir=(l,b=0,r=1)=>new THREE.Vector3(r*Math.cos(b*D2R)*Math.cos(l*D2R),r*Math.sin(b*D2R),-r*Math.cos(b*D2R)*Math.sin(l*D2R));
const hm=ms=>new Date(ms+IST).toISOString().slice(11,16);
const fmtIST=ms=>{const t=new Date(ms+IST);return[t.toUTCString().slice(5,16),t.toISOString().slice(11,16)];};
function sprite(txt,col,px,h){const c=document.createElement("canvas"),x=c.getContext("2d");const f=`600 ${px}px Mukta,"Noto Sans Devanagari",sans-serif`;x.font=f;const w=Math.ceil(x.measureText(txt).width)+16;c.width=w;c.height=px+18;x.font=f;x.lineWidth=6;x.strokeStyle="rgba(3,6,22,.85)";x.strokeText(txt,8,px+2);x.fillStyle=col;x.fillText(txt,8,px+2);
 const t=new THREE.CanvasTexture(c);t.minFilter=THREE.LinearFilter;const s=new THREE.Sprite(new THREE.SpriteMaterial({map:t,depthTest:false,transparent:true}));s.scale.set(h*w/(px+18),h,1);s.renderOrder=10;return s;}
function glow(col,size){const c=document.createElement("canvas");c.width=c.height=128;const x=c.getContext("2d");const g=x.createRadialGradient(64,64,0,64,64,64);g.addColorStop(0,col);g.addColorStop(0.25,col.replace(/[\d.]+\)$/,"0.45)"));g.addColorStop(1,"rgba(0,0,0,0)");x.fillStyle=g;x.fillRect(0,0,128,128);
 const s=new THREE.Sprite(new THREE.SpriteMaterial({map:new THREE.CanvasTexture(c),transparent:true,depthWrite:false,blending:THREE.AdditiveBlending}));s.scale.set(size,size,1);return s;}
function starfield(scene,R,n){const p=[];for(let i=0;i<n;i++){const u=Math.random()*2-1,a=Math.random()*Math.PI*2,q=Math.sqrt(1-u*u);p.push(R*q*Math.cos(a),R*u,R*q*Math.sin(a));}
 const g=new THREE.BufferGeometry();g.setAttribute("position",new THREE.Float32BufferAttribute(p,3));scene.add(new THREE.Points(g,new THREE.PointsMaterial({color:0xBFC8FF,size:1.4,sizeAttenuation:false,transparent:true,opacity:0.7})));}
const tmat=(c,o)=>new THREE.MeshBasicMaterial({color:c,transparent:true,opacity:o,side:THREE.DoubleSide,depthWrite:false});
function lineLoop(pts,col,op=1){return new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(pts),new THREE.LineBasicMaterial({color:col,transparent:op<1,opacity:op}));}
function makeStage(stageId,canvasId,fov,far){const st=$(stageId),cv=$(canvasId);const R=new THREE.WebGLRenderer({canvas:cv,antialias:true});R.setPixelRatio(Math.min(2,window.devicePixelRatio||1));
 const scene=new THREE.Scene();const cam=new THREE.PerspectiveCamera(fov,1,0.05,far);const ctl=new THREE.OrbitControls(cam,cv);ctl.enableDamping=true;ctl.enablePan=false;
 const o={st,cv,R,scene,cam,ctl,vis:true};const rs=()=>{const w=st.clientWidth,h=st.clientHeight;if(!w||!h)return;R.setSize(w,h,false);cam.aspect=w/h;cam.updateProjectionMatrix();};new ResizeObserver(rs).observe(st);rs();
 if("IntersectionObserver"in window)new IntersectionObserver(es=>{o.vis=es[0].isIntersecting;}).observe(st);return o;}
const speedOf=id=>+$(id).value;

/* ============ Moon, nodes and eclipses ============ */
{
const PH=$("#mphc"),phx=PH?PH.getContext("2d"):null;
const MARIA=[[0.28,-0.3,0.2],[0.02,-0.38,0.14],[0.33,0.08,0.17],[-0.12,-0.05,0.13],[-0.42,0.12,0.12],[0.0,0.3,0.1],[-0.25,0.42,0.08]];
function drawPhase(el){if(!phx)return;const W=PH.width,cx=W/2,cy=W/2,r=W*0.42;phx.clearRect(0,0,W,W);
 phx.fillStyle="#262A3E";phx.beginPath();phx.arc(cx,cy,r,0,7);phx.fill();
 const w=r*Math.cos(el*D2R),wax=el<180,sg=wax?1:-1;phx.save();phx.beginPath();
 for(let i=0;i<=60;i++){const y=-r+2*r*i/60,q=Math.sqrt(Math.max(0,1-(y/r)**2));phx.lineTo(cx+sg*r*q,cy+y);}
 for(let i=60;i>=0;i--){const y=-r+2*r*i/60,q=Math.sqrt(Math.max(0,1-(y/r)**2));phx.lineTo(cx+sg*w*q,cy+y);}
 phx.closePath();phx.clip();phx.fillStyle="#ECE7DA";phx.fillRect(0,0,W,W);phx.fillStyle="rgba(150,145,135,.55)";MARIA.forEach(([x,y,m])=>{phx.beginPath();phx.arc(cx+x*r,cy+y*r,m*r,0,7);phx.fill();});phx.restore();
 phx.strokeStyle="rgba(200,205,230,.35)";phx.lineWidth=1.5;phx.beginPath();phx.arc(cx,cy,r,0,7);phx.stroke();}
const ID=26,I0=5.145,K=Math.sin(ID*D2R)/Math.sin(I0*D2R);
// Earth–Moon system at scale S: Earth radius .6S, orbit 7S, Moon .16S; shadows sized so the Moon meets them when it really would
function makeEM(S,opt){const g=new THREE.Group();const ER=0.6*S,MR=0.16*S,OR=7*S;
 const earth=new THREE.Mesh(new THREE.SphereGeometry(ER,40,20),new THREE.MeshPhongMaterial({color:0x2D63B8,emissive:0x050C1C,shininess:12}));g.add(earth);
 const moon=new THREE.Mesh(new THREE.SphereGeometry(MR,28,14),new THREE.MeshPhongMaterial({color:0xD8D4CC,emissive:0x2A2A30,shininess:2}));g.add(moon);
 const node=new THREE.Group();g.add(node); // rotated by Ω; node line along local x
 const ring=[];for(let i=0;i<=180;i++){const u=i*2*D2R;ring.push(new THREE.Vector3(OR*Math.cos(u),OR*Math.sin(u)*Math.sin(ID*D2R),-OR*Math.sin(u)*Math.cos(ID*D2R)));}
 const orbit=lineLoop(ring,0xC9D3FF,0.75);node.add(orbit);
 if(opt.discs){const d=new THREE.Mesh(new THREE.CircleGeometry(OR,72),tmat(0x8FA8FF,0.10));d.rotation.x=-Math.PI/2+ID*D2R;node.add(d);
  const e=new THREE.Mesh(new THREE.CircleGeometry(OR*1.25,72),tmat(0xF2C14E,0.10));e.rotation.x=-Math.PI/2;g.add(e);
  g.add(lineLoop(Array.from({length:121},(_,i)=>dir(i*3,0,OR*1.25)),0xF2C14E,0.5));}
 const nl=new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(-OR*opt.nodeLen,0,0),new THREE.Vector3(OR*opt.nodeLen,0,0)]),new THREE.LineDashedMaterial({color:0xB98CFF,dashSize:0.35*S,gapSize:0.25*S}));nl.computeLineDistances();node.add(nl);
 const nm=new THREE.MeshBasicMaterial({color:0xB98CFF});const rahu=new THREE.Mesh(new THREE.OctahedronGeometry(0.2*S),nm),ketu=new THREE.Mesh(new THREE.OctahedronGeometry(0.2*S),nm);rahu.position.set(OR,0,0);ketu.position.set(-OR,0,0);node.add(rahu,ketu);
 const rl=sprite(opt.short?"राहू":"राहू · Rahu (ascending node)","#D2B6FF",30,opt.lh),kl=sprite(opt.short?"केतू":"केतू · Ketu (descending node)","#D2B6FF",30,opt.lh);rl.position.set(OR,opt.lh*1.1,0);kl.position.set(-OR,opt.lh*1.1,0);node.add(rl,kl);
 // Earth's shadow along local +x of 'sh' (rotated to point away from the Sun): umbra narrows to 0.75 ER at the Moon, penumbra widens to 1.28 ER
 const sh=new THREE.Group();g.add(sh);const L=OR*1.55;
 const um=new THREE.CylinderGeometry(ER*(1-L/(OR*4)),ER,L,40,1,true);um.rotateZ(-Math.PI/2);um.translate(L/2,0,0);const umbra=new THREE.Mesh(um,tmat(0x000000,0.62));umbra.renderOrder=2;sh.add(umbra);
 const pg=new THREE.CylinderGeometry(ER+0.34*ER*L/OR,ER,L,40,1,true);pg.rotateZ(-Math.PI/2);pg.translate(L/2,0,0);const pen=new THREE.Mesh(pg,tmat(0x3A3F66,0.22));pen.renderOrder=1;sh.add(pen);
 // the Moon's shadow towards Earth
 const msh=new THREE.Group();g.add(msh);const mu=new THREE.ConeGeometry(MR,OR*0.98,24,1,true);mu.rotateZ(-Math.PI/2);mu.translate(OR*0.49,0,0);msh.add(new THREE.Mesh(mu,tmat(0x000000,0.55)));
 const mp=new THREE.CylinderGeometry(MR+0.33*S,MR,OR,24,1,true);mp.rotateZ(-Math.PI/2);mp.translate(OR/2,0,0);msh.add(new THREE.Mesh(mp,tmat(0x3A3F66,0.16)));
 const lab={};if(opt.labels){lab.m=sprite("चंद्र · Moon","#E8E4DA",30,opt.lh);g.add(lab.m);lab.e=sprite("पृथ्वी · Earth","#BFD3FF",30,opt.lh);lab.e.position.set(0,-ER-opt.lh*0.9,0);g.add(lab.e);
  lab.s=sprite("पृथ्वीची छाया · Earth's shadow","#9AA3C7",28,opt.lh*0.9);sh.add(lab.s);lab.s.position.set(OR*1.4,-ER*2.8,0);}
 function set(st){node.rotation.y=st.node*D2R;sh.rotation.y=norm(st.sun+180)*D2R;const bd=Math.asin(Math.max(-1,Math.min(1,Math.sin(st.mlat*D2R)*K))) /D2R;
  moon.position.copy(dir(st.mlon,bd,OR));msh.position.copy(moon.position);msh.rotation.y=norm(st.sun+180)*D2R;
  const nearNew=Math.abs(((st.el+180)%360)-180)<40;msh.visible=nearNew;
  if(lab.m)lab.m.position.copy(moon.position.clone().add(new THREE.Vector3(0,-MR-opt.lh*0.8,0)));}
 return{g,set,earth,moon,nl,nm};}

const A=makeStage("#mnstage","#mncv",45,2000),B=makeStage("#mzstage","#mzcv",40,2000);
starfield(A.scene,900,700);starfield(B.scene,900,700);
// main: heliocentric
A.scene.add(new THREE.AmbientLight(0xffffff,0.10));A.scene.add(new THREE.PointLight(0xffffff,1.7));
const sunM=new THREE.Mesh(new THREE.SphereGeometry(3,32,16),new THREE.MeshBasicMaterial({color:0xFFD166}));A.scene.add(sunM);A.scene.add(glow("rgba(255,210,110,1)",16));
{const s=sprite("सूर्य · Sun","#FFD166",30,3.4);s.position.set(0,6,0);A.scene.add(s);}
const EO=40;A.scene.add(lineLoop(Array.from({length:181},(_,i)=>dir(i*2,0,EO)),0xF2C14E,0.45));
{const d=new THREE.Mesh(new THREE.RingGeometry(3.5,EO,96),tmat(0xF2C14E,0.05));d.rotation.x=-Math.PI/2;A.scene.add(d);}
const rasG=new THREE.Group();A.scene.add(rasG);
for(let j=0;j<12;j++){const a=j*30;rasG.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([dir(a,0,EO+14),dir(a,0,EO+20)]),new THREE.LineBasicMaterial({color:0x5D6AA8})));const s=sprite(RAS[j][0],"#FFD9A0",34,4.6);s.userData.l=a+15;rasG.add(s);}
rasG.add(lineLoop(Array.from({length:181},(_,i)=>dir(i*2,0,EO+14)),0x5D6AA8,0.6));rasG.add(lineLoop(Array.from({length:181},(_,i)=>dir(i*2,0,EO+20)),0x5D6AA8,0.6));
const emA=makeEM(1.9,{nodeLen:1.9,short:true,lh:3.0,labels:false});A.scene.add(emA.g);
const eLblA=sprite("पृथ्वी · Earth","#BFD3FF",30,3.2);A.scene.add(eLblA);
A.cam.position.set(0,88,100);A.ctl.minDistance=15;A.ctl.maxDistance=240;
// close-up: geocentric, ecliptic frame, Sun towards -x of the sun-group
B.scene.add(new THREE.AmbientLight(0xffffff,0.10));const sunLight=new THREE.DirectionalLight(0xffffff,1.6);B.scene.add(sunLight);B.scene.add(sunLight.target);
const emB=makeEM(3,{nodeLen:1.3,short:false,lh:2.0,labels:true,discs:true});B.scene.add(emB.g);
const sunArrow=new THREE.Group();B.scene.add(sunArrow);
{const ar=new THREE.ArrowHelper(new THREE.Vector3(1,0,0),new THREE.Vector3(-34,0,0),8,0xFFD166,1.8,1.0);sunArrow.add(ar);const s=sprite("सूर्यप्रकाश · sunlight →","#FFD166",30,2.2);s.position.set(-31,4.6,0);sunArrow.add(s);
 const sg=glow("rgba(255,210,110,1)",14);sg.position.set(-40,0,0);sunArrow.add(sg);}
B.cam.position.set(0,9,46);B.ctl.minDistance=10;B.ctl.maxDistance=120;
// time
let tms=Date.now(),mode="pause",prevSun=null;
// coming eclipses: Astronomy Engine when available (accurate local circumstances for Pune), else the simple model above
const AE=window.Astronomy,OBS=AE?new AE.Observer(LAT,LON,560):null;
function moonAlt(ms){const t=AE.MakeTime(new Date(ms)),e=AE.Equator(AE.Body.Moon,t,OBS,true,true);return AE.Horizon(t,OBS,e.ra,e.dec,"normal").altitude;}
function nodeOf(ms){const M=moon(ms);return norm(M.lon-M.node+90)<180?"rahu":"ketu";}
function lunarPune(le){const pk=le.peak.date.getTime(),m=60000;const P1=pk-le.sd_penum*m,P4=pk+le.sd_penum*m,U1=pk-le.sd_partial*m,U4=pk+le.sd_partial*m,U2=pk-le.sd_total*m,U3=pk+le.sd_total*m;
 const rows=[["Penumbral eclipse begins",P1]];if(le.sd_partial>0)rows.push(["Partial eclipse begins (Moon enters the dark shadow)",U1]);if(le.sd_total>0)rows.push(["Totality begins",U2]);rows.push(["Greatest eclipse",pk]);if(le.sd_total>0)rows.push(["Totality ends",U3]);if(le.sd_partial>0)rows.push(["Partial eclipse ends",U4]);rows.push(["Penumbral eclipse ends",P4]);
 const a=le.sd_partial>0?U1:P1,b=le.sd_partial>0?U4:P4;let v0=null,v1=null;for(let t=a;t<=b;t+=2*m){if(moonAlt(t)>0){if(v0===null)v0=t;v1=t;}}
 const main=le.kind==="penumbral"?"the eclipse":le.kind==="total"?`the eclipse (totality ${hm(U2)}–${hm(U3)})`:"the partial phase";let sum,vis=v0!==null;
 if(!vis)sum="Not seen: the Moon is below Pune's horizon";else if(v0-a<3*m&&b-v1<3*m)sum=`Whole of ${main} visible, ${hm(a)}–${hm(b)}; Moon ${moonAlt(pk).toFixed(0)}° up at greatest eclipse`;
 else if(v0-a>=3*m)sum=`Moon rises at about ${hm(v0)} with ${main} under way; visible until ${hm(v1)}`;else sum=`Visible from ${hm(v0)} until the Moon sets at about ${hm(v1)}`;
 const ob=le.kind==="total"?`Moon fully inside Earth's shadow for ${(2*le.sd_total).toFixed(0)} min`:le.kind==="partial"?`${Math.round(le.obscuration*100)}% of the Moon's disc inside the dark shadow at greatest`:`Only a faint shading; hard to notice`;
 return{vis,sum,ob,rows:rows.map(([l,t])=>[l,t,moonAlt(t),"Moon"])};}
function solarPune(g){const pk=g.peak.date.getTime();let L;try{L=AE.SearchLocalSolarEclipse(AE.MakeTime(new Date(pk-86400000)),OBS);}catch(e){L=null;}
 if(!L||Math.abs(L.peak.time.date.getTime()-pk)>86400000)return{vis:false,sum:"Not seen: the Moon's shadow does not reach Pune",ob:"",rows:[]};
 const ev=[["Eclipse begins",L.partial_begin],L.total_begin&&["Total/annular phase begins",L.total_begin],["Greatest eclipse",L.peak],L.total_end&&["Total/annular phase ends",L.total_end],["Eclipse ends",L.partial_end]].filter(Boolean);
 const rows=ev.map(([l,x])=>[l,x.time.date.getTime(),x.altitude,"Sun"]);const up=rows.filter(r=>r[2]>0);const vis=up.length>0||L.peak.altitude>0;
 let sum;if(!vis)sum="Not seen: the Sun is below Pune's horizon";else{const b=L.partial_begin,e=L.partial_end;sum=`${L.kind==="partial"?"Partial":L.kind==="annular"?"Annular":"Total"} from Pune: ${b.altitude>0?"begins "+hm(b.time.date.getTime()):"Sun rises already eclipsed"}, greatest ${hm(L.peak.time.date.getTime())}, ${e.altitude>0?"ends "+hm(e.time.date.getTime()):"Sun sets still eclipsed"}`;}
 return{vis,sum,ob:vis?`${Math.round(L.obscuration*100)}% of the Sun's disc covered at greatest${L.peak.altitude>0?`, Sun ${L.peak.altitude.toFixed(0)}° up`:""}`:"",rows};}
function buildECL(){if(!AE)return eclipses(Date.now()-86400000*20,365*4+20).map(e=>({...e,half:e.type.startsWith("lunar")?100*60000:150*60000,pune:{vis:e.vis,sum:e.vis?"Visible from Pune":"Not seen from Pune",ob:"",rows:[]}}));
 const out=[],t0=AE.MakeTime(new Date(Date.now()-86400000*20)),end=Date.now()+86400000*(365*4+20);
 let le=AE.SearchLunarEclipse(t0);while(le.peak.date.getTime()<end){const pk=le.peak.date.getTime();out.push({ms:pk,type:"lunar-"+le.kind,near:nodeOf(pk),half:le.sd_penum*60000,pune:lunarPune(le)});le=AE.NextLunarEclipse(le.peak);}
 let g=AE.SearchGlobalSolarEclipse(t0);while(g.peak.date.getTime()<end){const pk=g.peak.date.getTime();out.push({ms:pk,type:"solar-"+(g.kind==="hybrid"?"total":g.kind),near:nodeOf(pk),half:150*60000,pune:solarPune(g)});g=AE.NextGlobalSolarEclipse(g.peak);}
 return out.sort((a,b)=>a.ms-b.ms);}
let ECL=[];try{ECL=buildECL();}catch(err){ECL=eclipses(Date.now()-86400000*20,365*4+20).map(e=>({...e,half:100*60000,pune:{vis:e.vis,sum:"",ob:"",rows:[]}}));}
const tName={"lunar-total":["खग्रास चंद्रग्रहण","Total lunar"],"lunar-partial":["खंडग्रास चंद्रग्रहण","Partial lunar"],"lunar-penumbral":["छायाकल्प चंद्रग्रहण","Penumbral lunar"],"solar-total":["खग्रास सूर्यग्रहण","Total solar"],"solar-annular":["कंकणाकृती सूर्यग्रहण","Annular solar"],"solar-partial":["खंडग्रास सूर्यग्रहण","Partial solar"]};
function list(){const up=ECL.filter(e=>e.ms>Date.now()-86400000*2).slice(0,10);
 $("#mn-list").innerHTML=`<thead><tr><th>Date (IST)</th><th>Eclipse</th><th>Near</th><th>Seen from Pune?</th><th></th></tr></thead><tbody>`+up.map((e,i)=>{const [d,t]=fmtIST(e.ms);const n=tName[e.type]||[e.type,""];
  return`<tr><td style="white-space:nowrap">${d}<br><span class="mu">${t}</span></td><td><b>${n[0]}</b><br><span class="mu">${n[1]}</span></td><td>${e.near==="rahu"?"राहू · Rahu":"केतू · Ketu"}</td><td>${e.pune.vis?'<span class="yes">✓ </span>':''}<span class="${e.pune.vis?"":"mu"}">${e.pune.sum}</span></td><td><button data-ecl="${e.ms}">Details</button></td></tr>`;}).join("")+"</tbody>";}
function detail(e){const n=tName[e.type]||[e.type,""],[d]=fmtIST(e.ms);const P=e.pune;
 $("#mn-detail").innerHTML=`<h3 style="margin:0 0 4px">${n[0]} · ${n[1]} eclipse, ${d}</h3><p style="margin:0 0 8px">${P.vis?'<span class="yes">✓ </span>':''}${P.sum}.${P.ob?" "+P.ob+".":""}</p>`+(P.rows.length?`<div style="overflow-x:auto"><table class="ecl"><thead><tr><th>Stage</th><th>Time (IST)</th><th>${P.rows[0][3]==="Sun"?"Sun's":"Moon's"} height at Pune</th></tr></thead><tbody>${P.rows.map(([l,t,a])=>`<tr><td>${l}</td><td>${hm(t)}</td><td>${a>0?a.toFixed(0)+"°":'<span class="mu">below horizon</span>'}</td></tr>`).join("")}</tbody></table></div>`:"")+`<p class="hint" style="margin:8px 0 0">${e.type.startsWith("solar")?"Never look at the Sun directly or through binoculars or a telescope without a certified solar filter; ordinary sunglasses are not safe.":"A lunar eclipse is safe to watch with the naked eye, binoculars or a telescope."}</p>`;$("#mn-detail").hidden=false;}
list();
$("#mn-list").addEventListener("click",e=>{const b=e.target.closest("[data-ecl]");if(!b)return;tms=+b.dataset.ecl;setMode("pause");syncUI();const E=ECL.find(x=>x.ms===tms);if(E)detail(E);$("#mn-detail").scrollIntoView({behavior:"smooth",block:"nearest"});});
function syncUI(){const t=new Date(tms+IST);$("#mn-date").value=t.toISOString().slice(0,10);const m=t.getUTCHours()*60+t.getUTCMinutes();$("#mn-time").value=Math.round(m/10)*10;$("#mn-timeo").textContent=t.toISOString().slice(11,16);}
function fromUI(){const d=$("#mn-date").value;if(d)tms=Date.parse(d+"T00:00:00Z")-IST+(+$("#mn-time").value)*60000;}
function status(ms){const S=sun(ms),M=moon(ms);const el=norm(M.lon-S.lon);const pm=Math.asin(6378.14/M.dist)/D2R,sm=Math.asin(1737.4/M.dist)/D2R,ps=8.794/3600/S.R,ss=0.26656/S.R;
 const toAnti=Math.acos(Math.cos(M.lat*D2R)*Math.cos((el-180)*D2R))/D2R,toSun=Math.acos(Math.cos(M.lat*D2R)*Math.cos(el*D2R))/D2R;
 const ru=1.02*(0.99834*pm-ss+ps),rp=1.02*(0.99834*pm+ss+ps);let e=null;
 if(toAnti<ru-sm)e="lunar-total";else if(toAnti<ru+sm)e="lunar-partial";else if(toAnti<rp+sm)e="lunar-penumbral";
 else if(toSun<pm-ps+sm+ss)e=toSun<pm-ps?(sm>ss?"solar-total":"solar-annular"):"solar-partial";
 return{S,M,el,e};}
function update(){let {S,M,el,e}=status(tms);if(AE){const E=ECL.find(x=>Math.abs(tms-x.ms)<x.half);e=E?E.type:null;}const st={sun:S.lon,mlon:M.lon,mlat:M.lat,node:M.node,el};
 // main view
 const ep=dir(norm(S.lon+180),0,EO);emA.g.position.copy(ep);emA.set(st);eLblA.position.copy(ep.clone().add(new THREE.Vector3(0,-4.2,0)));
 const ay=ayan(tms);rasG.children.forEach(c=>{if(c.isSprite)c.position.copy(dir(c.userData.l,0,EO+17));});rasG.rotation.y=ay*D2R;
 let dn=norm(S.lon-M.node)%180;dn=Math.min(dn,180-dn);const season=dn<18;
 [emA,emB].forEach(m=>{m.nl.material.color.setHex(season?0xFF9F43:0xB98CFF);m.nm.color.setHex(season?0xFF9F43:0xB98CFF);});
 // close-up
 emB.set(st);const sd=dir(S.lon,0,1);sunLight.position.copy(sd.clone().multiplyScalar(60));sunArrow.rotation.y=norm(S.lon+180)*D2R;
 if(prevSun===null){const a=Math.max(0.6,Math.min(2.2,B.cam.aspect)),d=Math.max(44,28/(0.364*a));B.cam.position.copy(dir(S.lon+90,0,d)).setY(d*0.3);B.ctl.update();}else{let d=S.lon-prevSun;if(d>180)d-=360;if(d<-180)d+=360;B.cam.position.applyAxisAngle(new THREE.Vector3(0,1,0),d*D2R);}prevSun=S.lon;
 // readouts
 const ti=Math.floor(el/12),paksha=ti<15?"शुक्ल":"कृष्ण",tn=ti===14?"पौर्णिमा · full Moon":ti===29?"अमावस्या · new Moon":`${paksha} ${TITHI[ti%15]}`;
 const msid=norm(M.lon-ay),[d,t]=fmtIST(tms);const rN=rasOf(M.node-ay),kN=rasOf(M.node+180-ay);
 const badge=e?`<b style="color:#FF9F43">● ${tName[e][0]} · ${tName[e][1]} eclipse now</b>`:season?`<b style="color:#FF9F43">Eclipse season</b>: the Sun is ${dn.toFixed(0)}° from ${norm(S.lon-M.node+90)<180?"Rahu":"Ketu"}`:`Sun ${dn.toFixed(0)}° from the nearest node: no eclipse possible`;
 {const k=(1-Math.cos(el*D2R))/2,nm=el<6||el>354?"New Moon":el<84?"Waxing crescent":el<96?"First quarter":el<174?"Waxing gibbous":el<186?"Full Moon":el<264?"Waning gibbous":el<276?"Last quarter":"Waning crescent";
  drawPhase(el);if($("#mpht"))$("#mpht").innerHTML=`<b>${tn.split(" · ")[0]}</b><br>${nm}<br>${Math.round(k*100)}% lit`;}
 $("#mnclock").innerHTML=`<b>${d}</b> · ${t} IST<br>चंद्र: <b style="color:#E8E4DA">${tn}</b> · ${NAK[Math.floor(msid/(40/3))]}<br>राहू in <b style="color:#D2B6FF">${rN[0]}</b> · केतू in <b style="color:#D2B6FF">${kN[0]}</b><br>${badge}`;
 const off=Math.abs(M.lat),ns=M.lat>=0?"north":"south";const near=Math.min(Math.abs(el),360-el),nf=Math.abs(el-180);
 let msg;if(e)msg=e.startsWith("lunar")?"The full Moon is inside Earth's shadow.":"The Moon's shadow falls on Earth.";
 else if(near<20)msg=`New Moon: the Moon passes ${off.toFixed(1)}° ${ns==="north"?"above":"below"} the Sun, so its shadow misses Earth.`;
 else if(nf<20)msg=`Full Moon: the Moon passes ${off.toFixed(1)}° ${ns==="north"?"above":"below"} Earth's shadow.`;
 else msg=`${(Math.min(near,nf)/12.19).toFixed(0)} days from the ${near<nf?"new":"full"} Moon.`;
 $("#mzclock").innerHTML=`Moon ${off.toFixed(1)}° ${ns} of Earth's orbital plane <span style="color:#A6AECB">(drawn 5× steeper)</span><br>${msg}`;}
function setMode(m){mode=m;document.querySelectorAll("[data-mp]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.mp===m));}
document.querySelectorAll("[data-mp]").forEach(b=>b.onclick=()=>setMode(b.dataset.mp));
["#mn-date","#mn-time"].forEach(q=>$(q).addEventListener("input",()=>{setMode("pause");fromUI();syncUI();}));
$("#mn-today").onclick=()=>{tms=Date.now();setMode("pause");syncUI();};
$("#mn-next").onclick=()=>{const n=ECL.find(e=>e.ms>tms+3600000)||ECL[0];if(n){tms=n.ms;setMode("pause");syncUI();detail(n);}};
$("#mn-top").onclick=()=>{A.cam.position.set(0,150,0.01);A.ctl.update();};$("#mn-side").onclick=()=>{A.cam.position.set(0,8,135);A.ctl.update();};
let last=0;function frame(ts){let dt=last?Math.min(0.1,(ts-last)/1000):0;last=ts;dt*=speedOf("#mn-speed");
 if(mode==="month")tms+=dt*86400000;else if(mode==="year")tms+=dt*86400000*12;
 if(mode!=="pause")syncUI();
 if(A.vis||B.vis){update();if(A.vis){A.ctl.update();A.R.render(A.scene,A.cam);}if(B.vis){B.ctl.update();B.R.render(B.scene,B.cam);}}
 requestAnimationFrame(frame);}
syncUI();update();requestAnimationFrame(frame);
window.__moon={get t(){return tms},set t(v){tms=v;syncUI();},ECL};
}

/* ============ ISS and Earth's shadow (to scale, units of 1000 km) ============ */
{
const RE=6.371,H=0.42,RI=RE+H,INC=51.64;let PER=92.9*60000,SAT=null,TLE=null;
const C=makeStage("#isstage","#iscv",40,3000);starfield(C.scene,1200,900);
C.scene.add(new THREE.AmbientLight(0xffffff,0.07));const sl=new THREE.DirectionalLight(0xffffff,1.5);C.scene.add(sl);C.scene.add(sl.target);
const eq=(ra,dec,r=1)=>new THREE.Vector3(r*Math.cos(dec*D2R)*Math.cos(ra*D2R),r*Math.sin(dec*D2R),-r*Math.cos(dec*D2R)*Math.sin(ra*D2R));
const earthG=new THREE.Group();C.scene.add(earthG);
earthG.add(new THREE.Mesh(new THREE.SphereGeometry(RE,64,32),new THREE.MeshPhongMaterial({color:0x2D5FA8,emissive:0x040A18,shininess:18,specular:0x223355})));
{const m=new THREE.LineBasicMaterial({color:0x9FC1FF,transparent:true,opacity:0.22});
 for(let lo=0;lo<360;lo+=30){const p=[];for(let la=-90;la<=90;la+=3)p.push(eq(lo,la,RE*1.001));earthG.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(p),m));}
 for(let la=-60;la<=60;la+=30){const p=[];for(let lo=0;lo<=360;lo+=3)p.push(eq(lo,la,RE*1.001));earthG.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(p),m));}
 if(window.LAND){const pts=[];for(const r of LAND)for(let i=0;i+3<r.length;i+=2){pts.push(eq(r[i],r[i+1],RE*1.002),eq(r[i+2],r[i+3],RE*1.002));}
  const g=new THREE.BufferGeometry().setFromPoints(pts);earthG.add(new THREE.LineSegments(g,new THREE.LineBasicMaterial({color:0xBFE8B0,transparent:true,opacity:0.85})));}}
const pune=new THREE.Mesh(new THREE.SphereGeometry(0.07,12,8),new THREE.MeshBasicMaterial({color:0xFFD166}));pune.position.copy(eq(LON,LAT,RE*1.003));earthG.add(pune);
const puneL=sprite("पुणे · Pune","#FFD166",30,0.6);puneL.position.copy(eq(LON,LAT-4.5,RE+0.05));earthG.add(puneL);
const atm=new THREE.Mesh(new THREE.SphereGeometry(RE+0.1,64,32),new THREE.MeshBasicMaterial({color:0x7FC4FF,transparent:true,opacity:0.13,depthWrite:false}));C.scene.add(atm);
// Earth's shadow: a cylinder of Earth's radius stretching away from the Sun
const shG=new THREE.Group();C.scene.add(shG);{const L=420;const g=new THREE.CylinderGeometry(RE,RE*(1-L/1384),L,64,1,true);g.translate(0,-L/2,0);const m=new THREE.Mesh(g,tmat(0x27305E,0.42));m.renderOrder=3;shG.add(m);for(let k=1;k<=8;k++){const r=lineLoop(Array.from({length:73},(_,i)=>new THREE.Vector3(RE*Math.cos(i*5*D2R),-k*4.5,RE*Math.sin(i*5*D2R))),0x5A66A8,0.35);shG.add(r);}
 const s=sprite("पृथ्वीची छाया · Earth's shadow","#9AA3C7",28,0.85);s.position.set(RE+1.2,-16,0);shG.add(s);}
// orbit with lit / shadowed colouring
const NP=360,oPos=new Float32Array((NP+1)*3),oCol=new Float32Array((NP+1)*3);const og=new THREE.BufferGeometry();og.setAttribute("position",new THREE.BufferAttribute(oPos,3));og.setAttribute("color",new THREE.BufferAttribute(oCol,3));
const orbitL=new THREE.Line(og,new THREE.LineBasicMaterial({vertexColors:true}));C.scene.add(orbitL);
const iss=new THREE.Mesh(new THREE.OctahedronGeometry(0.09),new THREE.MeshBasicMaterial({color:0xFFFFFF}));C.scene.add(iss);const issG=glow("rgba(255,250,220,1)",0.9);C.scene.add(issG);
const issL=sprite("ISS · 420 km up","#FFF3B0",30,0.55);C.scene.add(issL);
const hLine=new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(),new THREE.Vector3(1,0,0)]),new THREE.LineBasicMaterial({color:0xFFF3B0}));C.scene.add(hLine);
const sight=new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(),new THREE.Vector3(1,0,0)]),new THREE.LineBasicMaterial({color:0x8BE28B}));C.scene.add(sight);
const sunA=new THREE.ArrowHelper(new THREE.Vector3(1,0,0),new THREE.Vector3(),3.2,0xFFD166,0.9,0.5);C.scene.add(sunA);const sunAL=sprite("सूर्यप्रकाश · sunlight","#FFD166",30,0.75);C.scene.add(sunAL);
const fixedL=[];function fixedLabel(txt,col,frac){const s=sprite(txt,col,32,frac);s.material.sizeAttenuation=false;s.userData.b=s.scale.clone();fixedL.push(s);return s;}
const moonM=new THREE.Mesh(new THREE.SphereGeometry(1.7374,48,24),new THREE.MeshPhongMaterial({color:0xD8D4CC,emissive:0x303036,shininess:2}));C.scene.add(moonM);
const moonL=fixedLabel("चंद्र · Moon","#E8E4DA",0.05);C.scene.add(moonL);
const moonRing=(()=>{const c=document.createElement("canvas");c.width=c.height=64;const x=c.getContext("2d");x.strokeStyle="#E8E4DA";x.lineWidth=3;x.beginPath();x.arc(32,32,26,0,7);x.stroke();const m=new THREE.SpriteMaterial({map:new THREE.CanvasTexture(c),transparent:true,depthTest:false,sizeAttenuation:false});const s=new THREE.Sprite(m);s.scale.set(0.05,0.05,1);s.renderOrder=9;return s;})();C.scene.add(moonRing);
const earthL=fixedLabel("पृथ्वी · Earth","#BFD3FF",0.05);C.scene.add(earthL);
const emLine=new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(),new THREE.Vector3(1,0,0)]),new THREE.LineDashedMaterial({color:0x8E97C9,dashSize:4,gapSize:3}));C.scene.add(emLine);
const farG=new THREE.Group();C.scene.add(farG);
farG.add(lineLoop(Array.from({length:181},(_,i)=>eq(i*2,0,42.164)),0x6FA3F0,0.55));
{const gp=new THREE.Group();gp.rotation.x=55*D2R;gp.add(lineLoop(Array.from({length:181},(_,i)=>eq(i*2,0,26.571)),0x8BE28B,0.45));farG.add(gp);}
const moonOrb=new THREE.Group();moonOrb.add(lineLoop(Array.from({length:241},(_,i)=>dir(i*1.5,0,384.4)),0xC9C4B8,0.45));C.scene.add(moonOrb);
const olay=document.createElement("div");olay.className="olay";C.st.appendChild(olay);
const lsvg=document.createElementNS("http://www.w3.org/2000/svg","svg");lsvg.setAttribute("class","olines");olay.appendChild(lsvg);
const OL=[["ISS · 420 km","#FFF3B0",6.791],["GPS · 20,200 km","#A8E6A8",26.571],["भूस्थिर उपग्रह · geostationary · 35,786 km","#9FC1FF",42.164],["चंद्राची कक्षा · Moon's orbit · ~3,84,400 km","#E8E4DA",384.4]].map(([t,c,r])=>{
 const el=document.createElement("div");el.className="olab";el.textContent=t;el.style.color=c;el.style.borderColor=c;olay.appendChild(el);
 const ln=document.createElementNS("http://www.w3.org/2000/svg","line"),dt=document.createElementNS("http://www.w3.org/2000/svg","circle");ln.setAttribute("stroke",c);ln.setAttribute("stroke-width","1.4");dt.setAttribute("r","3.5");dt.setAttribute("fill",c);lsvg.append(ln,dt);
 return{el,ln,dt,r,c};});
const c55=Math.cos(55*D2R),s55=Math.sin(55*D2R);
function issBasis(){const a=issPos(tms),b=issPos(tms+PER/4),r=a.length();const u=a.clone().normalize(),w=b.clone().sub(u.clone().multiplyScalar(b.dot(u))).normalize();return[u,w];}
const _q=new THREE.Vector3(),_o=new THREE.Vector3();
function placeOrbitLabels(bases,visFlags){const w=C.st.clientWidth,h=C.st.clientHeight;_o.set(0,0,0).project(C.cam);const ox=(_o.x+1)/2*w,oy=(1-_o.y)/2*h;
 const sr=C.st.getBoundingClientRect(),blk=["#isstage .over","#isclock","#is-scale"].map(q=>{const r=$(q).getBoundingClientRect();return{x0:r.left-sr.left-4,y0:r.top-sr.top-4,x1:r.right-sr.left+4,y1:r.bottom-sr.top+4};});
 // screen points of every visible ring, so labels avoid all orbit lines
 const pts=OL.map((o,k)=>{if(!visFlags[k])return[];const [u,v]=bases[k],a=[];for(let j=0;j<144;j++){const t=j*2.5*D2R;const P=u.clone().multiplyScalar(Math.cos(t)*o.r).add(v.clone().multiplyScalar(Math.sin(t)*o.r));_q.copy(P).project(C.cam);if(_q.z>1)continue;a.push({P,x:(_q.x+1)/2*w,y:(1-_q.y)/2*h});}return a;});
 const allPts=pts.flat(),placed=[];
 OL.forEach((o,k)=>{o.el.style.display="none";o.ln.setAttribute("visibility","hidden");o.dt.setAttribute("visibility","hidden");if(!visFlags[k])return;
  const P=pts[k];let maxr=0;P.forEach(p=>{maxr=Math.max(maxr,Math.hypot(p.x-ox,p.y-oy));});if(maxr<40)return;
  o.el.style.display="block";const bw=o.el.offsetWidth,bh=o.el.offsetHeight;let best=null;
  for(let j=0;j<P.length;j+=2){const p=P[j];if(p.x<8||p.x>w-8||p.y<8||p.y>h-8)continue;let dx=p.x-ox,dy=p.y-oy,dl=Math.hypot(dx,dy)||1;dx/=dl;dy/=dl;
   for(const L of [34,58,86]){const ax=p.x+dx*L,ay=p.y+dy*L;const bx=dx>=0?ax:ax-bw,by=ay-bh/2+dy*bh*0.35;const b={x0:bx,y0:by,x1:bx+bw,y1:by+bh};
    if(b.x0<6||b.y0<6||b.x1>w-6||b.y1>h-6)continue;const hit=r=>!(b.x1<r.x0||b.x0>r.x1||b.y1<r.y0||b.y0>r.y1);if(blk.some(hit)||placed.some(hit))continue;
    let cross=0;for(const q of allPts)if(q.x>b.x0-5&&q.x<b.x1+5&&q.y>b.y0-5&&q.y<b.y1+5)cross++;
    if(Math.hypot(ox-(b.x0+b.x1)/2,oy-(b.y0+b.y1)/2)<30)cross+=50;
    const score=cross*1000+L+b.y0*0.3;if(!best||score<best.score)best={score,b,p,ax,ay};}}
  if(!best){o.el.style.display="none";return;}
  const b=best.b;o.el.style.transform=`translate(${b.x0.toFixed(0)}px,${b.y0.toFixed(0)}px)`;placed.push({x0:b.x0-4,y0:b.y0-4,x1:b.x1+4,y1:b.y1+4});
  const ex=Math.max(b.x0,Math.min(b.x1,best.p.x)),ey=Math.max(b.y0,Math.min(b.y1,best.p.y));
  o.ln.setAttribute("x1",best.p.x.toFixed(1));o.ln.setAttribute("y1",best.p.y.toFixed(1));o.ln.setAttribute("x2",ex.toFixed(1));o.ln.setAttribute("y2",ey.toFixed(1));o.dt.setAttribute("cx",best.p.x.toFixed(1));o.dt.setAttribute("cy",best.p.y.toFixed(1));
  o.ln.setAttribute("visibility","visible");o.dt.setAttribute("visibility","visible");});}
const nearOnly=[issL,puneL,sunAL,sunA];
function moonVec(ms){const M=moon(ms);const v=eclToEq(M.lon,M.lat,oblq(ms));return{p:new THREE.Vector3(v[0],v[2],-v[1]).multiplyScalar(M.dist/1000),d:M.dist};}
let zoom=null,zoomedOut=false;
function animTo(pos,tgt,dur){zoom={t0:performance.now(),dur,p0:C.cam.position.clone(),t0v:C.ctl.target.clone(),p1:pos,t1:tgt};C.ctl.enabled=false;}
function zoomOut(){const m=moonVec(tms).p,mh=m.clone().normalize(),up=new THREE.Vector3(0,1,0);const side=mh.clone().cross(up).normalize(),u2=up.clone().sub(mh.clone().multiplyScalar(up.dot(mh))).normalize();
 const c=side.multiplyScalar(0.85).add(u2.multiplyScalar(0.5)).normalize();const a=Math.max(0.6,Math.min(1.9,C.cam.aspect));const D=m.length()*1.6/(0.728*a);const tg=m.clone().multiplyScalar(0.5);animTo(tg.clone().add(c.multiplyScalar(D)),tg,6500);}
let tms=Date.now(),mode="pause",RAAN=0,U0=0,T0=Date.now(),orbKey="";
function sunVec(ms){const S=sun(ms);const v=eclToEq(S.lon,0,oblq(ms));return new THREE.Vector3(v[0],v[2],-v[1]);}
function issPos(ms){if(SAT){const pv=satellite.propagate(SAT,new Date(ms));if(pv&&pv.position&&pv.position.x!==undefined){const q=pv.position;return new THREE.Vector3(q.x/1000,q.z/1000,-q.y/1000);}}return issTyp(ms);}
function issTyp(ms){const u=(U0+360*(ms-T0)/PER)*D2R,O=RAAN*D2R,i=INC*D2R;const X=Math.cos(O)*Math.cos(u)-Math.sin(O)*Math.sin(u)*Math.cos(i),Y=Math.sin(O)*Math.cos(u)+Math.cos(O)*Math.sin(u)*Math.cos(i),Z=Math.sin(u)*Math.sin(i);return new THREE.Vector3(X,Z,-Y).multiplyScalar(RI);}
const inShadow=(p,s)=>{const d=p.dot(s);return d<0&&p.clone().sub(s.clone().multiplyScalar(d)).length()<RE;};
const puneW=ms=>eq(gmst(ms)+LON,LAT,RE);
function sunAltPune(ms){const s=sunVec(ms),o=puneW(ms).normalize();return Math.asin(s.dot(o))/D2R;}
function setupPass(){// today, the first time after 17:00 IST that the Sun is 13° below Pune's horizon; ISS overhead then
 const d0=Date.parse(new Date(Date.now()+IST).toISOString().slice(0,10)+"T17:00:00Z")-IST;let tp=d0;for(let k=0;k<240;k++){if(sunAltPune(d0+k*60000)<-13){tp=d0+k*60000;break;}}
 const a=norm(gmst(tp)+LON),u=Math.asin(Math.sin(LAT*D2R)/Math.sin(INC*D2R))/D2R;RAAN=norm(a-Math.atan2(Math.cos(INC*D2R)*Math.sin(u*D2R),Math.cos(u*D2R))/D2R);U0=u;T0=tp;tms=tp-4*60000;setMode("pause");syncUI();viewSide();}
const onorm=()=>issPos(tms).cross(issPos(tms+PER/4)).normalize();
function viewPune(){const o=puneW(tms).normalize(),n=onorm();C.cam.position.copy(o.multiplyScalar(Math.cos(0.75)).add(n.multiplyScalar(Math.sin(0.75))).normalize().multiplyScalar(15));C.ctl.target.set(0,0,0);C.ctl.update();}
function sidePos(){const s=sunVec(tms),o=puneW(tms).normalize();const c=s.clone().cross(o).normalize();if(c.y<0)c.negate();return c.multiplyScalar(25);}
function viewSide(){if(zoomedOut){animTo(sidePos(),new THREE.Vector3(),4500);return;}C.cam.position.copy(sidePos());C.ctl.target.set(0,0,0);C.ctl.update();}
let follow=false;
function update(){const s=sunVec(tms);sl.position.copy(s.clone().multiplyScalar(50));
 const g=gmst(tms);earthG.rotation.y=g*D2R;
 shG.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0),s);// cylinder built along -y, so +y faces the Sun
 const ok=Math.round(tms/15000)+(SAT?"s":"t")+RAAN;if(ok!==orbKey){orbKey=ok;for(let i=0;i<=NP;i++){const p=issPos(tms+(i/NP-0.5)*PER);oPos.set([p.x,p.y,p.z],i*3);oCol.set(inShadow(p,s)?[0.32,0.35,0.55]:[1,0.95,0.69],i*3);}
 og.attributes.position.needsUpdate=og.attributes.color.needsUpdate=true;og.computeBoundingSphere();}
 const p=issPos(tms),dark=inShadow(p,s);iss.position.copy(p);issG.position.copy(p);issG.visible=!dark;iss.material.color.setHex(dark?0x555C80:0xFFFFFF);
 const up=p.clone().normalize();issL.position.copy(p.clone().add(up.clone().multiplyScalar(0.8)));hLine.geometry.setFromPoints([up.clone().multiplyScalar(RE),p]);
 sunA.position.copy(s.clone().multiplyScalar(RE+4.2));sunA.setDirection(s.clone().negate());sunAL.position.copy(s.clone().multiplyScalar(RE+4.6).add(new THREE.Vector3(0,0.7,0)));
 // as seen from Pune
 const o=puneW(tms),oh=o.clone().normalize(),rel=p.clone().sub(o),alt=Math.asin(rel.clone().normalize().dot(oh))/D2R;
 const nth=new THREE.Vector3(0,1,0).sub(oh.clone().multiplyScalar(oh.y)).normalize(),est=nth.clone().cross(oh);const az=norm(Math.atan2(rel.dot(est),rel.dot(nth))/D2R);
 const sAlt=Math.asin(s.dot(oh))/D2R;sight.visible=alt>0;if(alt>0){sight.geometry.setFromPoints([o.clone().multiplyScalar(1.002),p]);sight.material.color.setHex(!dark&&sAlt<-6?0x8BE28B:0x7A8099);}
 if(follow){const tgt=p.clone().multiplyScalar(1+5/RI);C.cam.position.lerp(tgt.add(new THREE.Vector3(0,1.2,0)),0.15);C.ctl.target.copy(p);}
 const lat=Math.asin(p.y/RI)/D2R,lon=norm(Math.atan2(-p.z,p.x)/D2R-g+180)-180;
 const dirs=["N","NE","E","SE","S","SW","W","NW"],cd=dirs[Math.round(az/45)%8];
 const sky=sAlt>0?"day":sAlt>-6?"civil twilight":sAlt>-12?"nautical twilight":sAlt>-18?"astronomical twilight":"dark";
 let vis;if(alt<=0)vis=`below Pune's horizon`;else if(dark)vis=`<b style="color:#9AA3C7">in the sky but in Earth's shadow: invisible</b>`;else if(sAlt>-6)vis=`above Pune but the sky is too bright`;else vis=`<b style="color:#8BE28B">visible from Pune: a bright moving star</b>`;
 const mv=moonVec(tms);moonM.position.copy(mv.p);moonL.position.copy(mv.p.clone().add(new THREE.Vector3(0,7,0)));moonRing.position.copy(mv.p);
 emLine.geometry.setFromPoints([new THREE.Vector3(),mv.p]);emLine.computeLineDistances();
 const cd2=C.cam.position.distanceTo(C.ctl.target),far=cd2>45;[moonL,moonRing,earthL,emLine,moonOrb].forEach(o=>o.visible=far);farG.visible=cd2>30&&cd2<900;nearOnly.forEach(o=>o.visible=cd2<120);issL.visible=cd2<=30;earthL.position.set(0,-RE-cd2*0.05,0);moonL.position.copy(mv.p.clone().add(new THREE.Vector3(0,cd2*0.05,0)));{const m2=moonVec(tms+6*3600000).p;const n=mv.p.clone().cross(m2).normalize();moonOrb.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0),n);}const af=Math.min(1,C.cam.aspect*1.05);fixedL.forEach(q=>q.scale.copy(q.userData.b).multiplyScalar(af));
 {const mq=moonOrb.quaternion;placeOrbitLabels([issBasis(),[new THREE.Vector3(1,0,0),new THREE.Vector3(0,s55,-c55)],[new THREE.Vector3(1,0,0),new THREE.Vector3(0,0,-1)],[new THREE.Vector3(1,0,0).applyQuaternion(mq),new THREE.Vector3(0,0,-1).applyQuaternion(mq)]],[cd2>30,farG.visible,farG.visible,far]);}
 const [d,t]=fmtIST(tms);
 $("#isclock").innerHTML=`<b>${d}</b> · ${t} IST<br>ISS: ${dark?'<b style="color:#9AA3C7">● in Earth\'s shadow</b>':'<b style="color:#FFF3B0">☀ in sunlight</b>'} · over ${Math.abs(lat).toFixed(0)}°${lat>=0?"N":"S"} ${Math.abs(lon).toFixed(0)}°${lon>=0?"E":"W"}<br>Pune: Sun ${sAlt.toFixed(0)}° (${sky})${alt>0?` · ISS ${alt.toFixed(0)}° up in the ${cd}`:""}<br>${vis}<br>Moon: ${Math.round(mv.d).toLocaleString("en-IN")} km away, ${Math.round((mv.d-6371)/420)}× the ISS height`;}
function syncUI(){const t=new Date(tms+IST);const m=t.getUTCHours()*60+t.getUTCMinutes();$("#is-time").value=m;$("#is-timeo").textContent=t.toISOString().slice(11,16);}
$("#is-time").addEventListener("input",()=>{const t=new Date(tms+IST);const m0=t.getUTCHours()*60+t.getUTCMinutes();tms+=((+$("#is-time").value)-m0)*60000;setMode("pause");syncUI();});
function setMode(m){mode=m;document.querySelectorAll("[data-ip]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.ip===m));}
document.querySelectorAll("[data-ip]").forEach(b=>b.onclick=()=>setMode(b.dataset.ip));
$("#is-pass").onclick=()=>{if(!SAT){setupPass();return;}const n=PASSES.find(p=>p.vis&&p.end>tms+60000);if(n)showPass(n);};
$("#is-now").onclick=()=>{setMode("live");tms=Date.now();syncUI();};$("#is-pune").onclick=()=>{follow=false;$("#is-follow").setAttribute("aria-pressed",false);if(zoomedOut){const o=puneW(tms).normalize(),n=onorm();animTo(o.multiplyScalar(Math.cos(0.75)).add(n.multiplyScalar(Math.sin(0.75))).normalize().multiplyScalar(15),new THREE.Vector3(),4500);}else viewPune();};$("#is-sideb").onclick=()=>{follow=false;$("#is-follow").setAttribute("aria-pressed",false);viewSide();};
$("#is-shadow").onclick=()=>{shG.visible=!shG.visible;$("#is-shadow").setAttribute("aria-pressed",shG.visible);};
$("#is-follow").onclick=()=>{if(zoomedOut||zoom)return;follow=!follow;$("#is-follow").setAttribute("aria-pressed",follow);if(!follow){C.ctl.target.set(0,0,0);viewPune();}};
C.ctl.minDistance=7.5;C.ctl.maxDistance=1500;
$("#is-zoom").onclick=()=>{follow=false;$("#is-follow").setAttribute("aria-pressed",false);if(zoomedOut){animTo(sidePos(),new THREE.Vector3(),5000);}else zoomOut();};
let last=0;function frame(ts){let dt=last?Math.min(0.1,(ts-last)/1000):0;last=ts;dt*=speedOf("#is-speed");
 if(mode==="orbit")tms+=dt*180000;else if(mode==="day")tms+=dt*2880000;else if(mode==="live")tms=Date.now();
 if(mode!=="pause")syncUI();
 if(zoom){let k=Math.min(1,(performance.now()-zoom.t0)/zoom.dur);const e=k<0.5?2*k*k:1-Math.pow(-2*k+2,2)/2;
  const r0=zoom.p0.distanceTo(zoom.t0v),r1=zoom.p1.distanceTo(zoom.t1),r=r0*Math.pow(r1/r0,e),f=(r-r0)/(r1-r0||1);
  const tg=zoom.t0v.clone().lerp(zoom.t1,Math.max(0,Math.min(1,f)));const d0=zoom.p0.clone().sub(zoom.t0v).normalize(),d1=zoom.p1.clone().sub(zoom.t1).normalize();
  const q=new THREE.Quaternion().setFromUnitVectors(d0,d1);const qi=new THREE.Quaternion().slerp(q,e);C.ctl.target.copy(tg);C.cam.position.copy(tg.clone().add(d0.clone().applyQuaternion(qi).multiplyScalar(r)));C.cam.lookAt(tg);
  if(k>=1){zoomedOut=r1>100;zoom=null;C.ctl.enabled=true;$("#is-zoom").textContent=zoomedOut?"Back to the ISS":"Zoom out to the Moon";}}
 if(C.vis){const D=C.cam.position.distanceTo(C.ctl.target),nr=Math.max(0.05,D*0.006);if(Math.abs(nr-C.cam.near)>1e-4){C.cam.near=nr;C.cam.updateProjectionMatrix();}
  update();if(!zoom)C.ctl.update();C.R.render(C.scene,C.cam);
  const hpx=C.st.clientHeight||1,upp=2*D*Math.tan(20*D2R)/hpx,km=110*upp*1000,p10=Math.pow(10,Math.floor(Math.log10(km))),nice=[5,2,1].map(q=>q*p10).find(q=>q<=km);
  $("#is-scale i").style.width=(nice/1000/upp).toFixed(0)+"px";$("#is-scale span").textContent=nice.toLocaleString("en-IN")+" km";}
 requestAnimationFrame(frame);}
// ---- real orbit: latest published elements (CelesTrak), SGP4 in the browser ----
const TLE_FALLBACK=["1 25544U 98067A   26335.07125331  .00004085  00000+0  80422-4 0  9997","2 25544  51.6310 194.2028 0007427  83.0568 277.1266 15.49666438597626"];
let PASSES=[];
function lookFrom(ms,p){const o=puneW(ms),oh=o.clone().normalize(),rel=p.clone().sub(o),alt=Math.asin(rel.clone().normalize().dot(oh))/D2R;const nth=new THREE.Vector3(0,1,0).sub(oh.clone().multiplyScalar(oh.y)).normalize(),est=nth.clone().cross(oh);return{alt,az:norm(Math.atan2(rel.dot(est),rel.dot(nth))/D2R),range:rel.length()*1000,sAlt:Math.asin(sunVec(ms).dot(oh))/D2R};}
const DIRS=["N","NNE","NE","ENE","E","ESE","SE","SSE","S","SSW","SW","WSW","W","WNW","NW","NNW"],cdir=a=>DIRS[Math.round(a/22.5)%16];
function findPasses(from,days){const out=[];let cur=null;const step=20000;
 for(let t=from;t<from+days*86400000;t+=step){const p=issPos(t),L=lookFrom(t,p);
  if(L.alt>10){const lit=!inShadow(p,sunVec(t)),seen=lit&&L.sAlt<-6;if(!cur)cur={start:t,az0:L.az,max:-1,vis:false,v0:null,v1:null,mag:9};
   if(L.alt>cur.max){cur.max=L.alt;cur.tmax=t;cur.azm=L.az;}if(seen){cur.vis=true;if(cur.v0===null){cur.v0=t;cur.vaz0=L.az;cur.valt0=L.alt;}cur.v1=t;cur.vaz1=L.az;cur.valt1=L.alt;cur.mag=Math.min(cur.mag,-1.3+5*Math.log10(L.range/1000));}cur.end=t;cur.az1=L.az;}
  else if(cur){out.push(cur);cur=null;}}
 return out;}
function passTable(){const vis=PASSES.filter(p=>p.vis&&p.end>Date.now()-600000).slice(0,8);const el=$("#is-passes");if(!el)return;
 if(!vis.length){el.innerHTML=`<tbody><tr><td>No visible passes over Pune in the next 5 days: the station crosses only in daylight or inside Earth's shadow. Check again in a few days.</td></tr></tbody>`;return;}
 el.innerHTML=`<thead><tr><th>Date</th><th>Appears</th><th>Highest</th><th>Disappears</th><th>Brightness</th><th></th></tr></thead><tbody>`+vis.map(p=>{const [d]=fmtIST(p.v0);const fade=p.v1<p.end-30000;
  return`<tr><td style="white-space:nowrap">${d}</td><td style="white-space:nowrap">${hm(p.v0)} · ${cdir(p.vaz0)} <span class="mu">${p.valt0.toFixed(0)}°</span></td><td style="white-space:nowrap">${hm(p.tmax)} · ${cdir(p.azm)} <b>${p.max.toFixed(0)}°</b></td><td style="white-space:nowrap">${hm(p.v1)} · ${cdir(p.vaz1)} <span class="mu">${p.valt1.toFixed(0)}°${fade?", fades into shadow":""}</span></td><td>${p.mag<-2.5?"very bright":p.mag<-1.5?"bright":"fair"} <span class="mu">(mag ${p.mag.toFixed(1)})</span></td><td><button data-pass="${p.start}">Show</button></td></tr>`;}).join("")+"</tbody>";}
function showPass(p){setMode("pause");tms=p.v0-60000;syncUI();follow=false;$("#is-follow").setAttribute("aria-pressed",false);if(zoomedOut)animTo(sidePos(),new THREE.Vector3(),3000);else viewSide();$("#isstage").scrollIntoView({behavior:"smooth",block:"center"});}
document.addEventListener("click",e=>{const b=e.target.closest("[data-pass]");if(!b)return;const p=PASSES.find(x=>x.start===+b.dataset.pass);if(p)showPass(p);});
function useTLE(l1,l2,src){try{const sr=satellite.twoline2satrec(l1,l2);if(!sr||sr.error)return false;SAT=sr;PER=2*Math.PI/sr.no*60000;TLE={src,epoch:(sr.jdsatepoch-2440587.5)*86400000};}catch(e){return false;}
 const age=(Date.now()-TLE.epoch)/86400000;$("#is-src").innerHTML=`Orbit data: ${src}, published ${fmtIST(TLE.epoch)[0]} (${age<1?Math.round(age*24)+" hours":age.toFixed(1)+" days"} old).${age>10?' <b style="color:#E5533D">This is old: passes may be off by several minutes.</b>':""} The station's position and the passes below are computed in your browser.`;
 orbKey="";setMode("live");tms=Date.now();syncUI();viewSide();setTimeout(()=>{PASSES=findPasses(Date.now()-600000,5);passTable();},50);return true;}
async function loadTLE(){if(!window.satellite){$("#is-src").textContent="The orbit library did not load, so a typical orbit is shown instead of the real one.";return;}
 try{const c=JSON.parse(localStorage.getItem("iss-tle")||"null");if(c&&Date.now()-c.t<6*3600000&&useTLE(c.l1,c.l2,c.src))return;}catch(e){}
 const tryGet=async(u,parse)=>{const ac=new AbortController();const to=setTimeout(()=>ac.abort(),8000);try{const r=await fetch(u,{signal:ac.signal});if(!r.ok)return null;return parse(await r.text());}catch(e){return null;}finally{clearTimeout(to);}};
 let got=await tryGet("https://celestrak.org/NORAD/elements/gp.php?CATNR=25544&FORMAT=TLE",t=>{const L=t.trim().split(/\r?\n/);return L.length>=3&&L[1].startsWith("1 ")?{l1:L[1].trim(),l2:L[2].trim(),src:"CelesTrak"}:null;});
 if(!got)got=await tryGet("https://api.wheretheiss.at/v1/satellites/25544/tles",t=>{const j=JSON.parse(t);return j.line1?{l1:j.line1,l2:j.line2,src:"wheretheiss.at"}:null;});
 if(got&&useTLE(got.l1,got.l2,got.src)){try{localStorage.setItem("iss-tle",JSON.stringify({...got,t:Date.now()}));}catch(e){}return;}
 useTLE(TLE_FALLBACK[0],TLE_FALLBACK[1],"stored copy (the live source could not be reached)");}
setupPass();update();requestAnimationFrame(frame);loadTLE();
window.__iss={get passes(){return PASSES},get sat(){return !!SAT},get zoomed(){return zoomedOut},get t(){return tms},set t(v){tms=v;syncUI();},issPos,sunVec};
}


/* ============ Sun and Moon: distance and size ============ */
{
const cv=$("#jcv");if(cv){
const x=cv.getContext("2d"),st=$("#jstage");const CK=299792.458,RE_=6371,RM=1737.4,RS=696000,XM=384400,XS=149597871;
let W=0,H=0,dpr=1,D=0,play=false;const stars=Array.from({length:160},()=>[Math.random(),Math.random(),Math.random()*1.2+0.3]);
const inr=n=>Math.round(n).toLocaleString("en-IN");
function rs(){dpr=Math.min(2,window.devicePixelRatio||1);W=st.clientWidth;H=st.clientHeight;cv.width=W*dpr;cv.height=H*dpr;draw();}
new ResizeObserver(rs).observe(st);
const lbl=(t,X,Y,c,al="center",f=15)=>{x.font=`600 ${f}px Mukta,"Noto Sans Devanagari",sans-serif`;x.textAlign=al;x.lineWidth=4;x.strokeStyle="rgba(3,6,22,.9)";x.strokeText(t,X,Y);x.fillStyle=c;x.fillText(t,X,Y);};
function carTime(km){const h=km/100;if(h<48)return`${h.toFixed(0)} hours`;const d=h/24;if(d<730)return`${inr(d)} days`;return`${inr(d/365.25)} years`;}
function draw(){if(!W)return;x.setTransform(dpr,0,0,dpr,0,0);x.fillStyle="#030616";x.fillRect(0,0,W,H);
 stars.forEach(([a,b,r])=>{x.fillStyle="rgba(200,210,255,.6)";x.fillRect(a*W,b*(H-60),r,r);});
 const s=(W<600?10:14)/(2*RE_),tx=W*0.3,cy=(H-56)/2+8,sx=X=>tx+(X-D)*s;
 // track and light-time ticks
 x.strokeStyle="rgba(140,150,200,.35)";x.setLineDash([4,6]);x.beginPath();x.moveTo(0,cy);x.lineTo(W,cy);x.stroke();x.setLineDash([]);
 const lsec=CK;const vis0=D-tx/s,vis1=D+(W-tx)/s;
 if(vis1/lsec<90){for(let k=Math.max(1,Math.floor(vis0/lsec));k<=Math.ceil(vis1/lsec);k++){const X=sx(k*lsec);if(X<-50||X>W+50)continue;x.strokeStyle="rgba(255,243,176,.5)";x.beginPath();x.moveTo(X,cy-8);x.lineTo(X,cy+8);x.stroke();lbl(`${k} light-second${k>1?"s":""}`,X,cy+26,"#C9C29A","center",12.5);}}
 for(let k=Math.max(1,Math.floor(vis0/(60*lsec)));k<=Math.ceil(vis1/(60*lsec));k++){const X=sx(k*60*lsec);if(X<-80||X>W+80)continue;x.strokeStyle="rgba(255,209,102,.8)";x.beginPath();x.moveTo(X,cy-14);x.lineTo(X,cy+14);x.stroke();lbl(`${k} light-minute${k>1?"s":""}`,X,cy+32,"#FFD166","center",13);}
 // Sun
 {const X=sx(XS),r=RS*s;if(X-r<W+40){const g=x.createRadialGradient(X,cy,r*0.2,X,cy,r*1.15);g.addColorStop(0,"#FFF4C8");g.addColorStop(0.75,"#FFC24A");g.addColorStop(0.87,"#F08A1C");g.addColorStop(1,"rgba(240,138,28,0)");x.fillStyle=g;x.beginPath();x.arc(X,cy,r*1.15,0,7);x.fill();lbl("सूर्य · Sun: 109 Earths wide",Math.max(10,X-r-12),cy-44,"#FFD166",X-r-12>200?"right":"left");}}
 // Earth and Moon
 {const X=sx(0),r=RE_*s;if(X>-30&&X<W+30){x.fillStyle="#2D63B8";x.beginPath();x.arc(X,cy,r,0,7);x.fill();x.strokeStyle="#7FC4FF";x.lineWidth=1;x.stroke();lbl("पृथ्वी · Earth",X,cy-r-10,"#BFD3FF");}}
 {const X=sx(XM),r=Math.max(1.5,RM*s);if(X>-30&&X<W+30){x.fillStyle="#D8D4CC";x.beginPath();x.arc(X,cy,r,0,7);x.fill();lbl("चंद्र · Moon",X,cy-r-10,"#E8E4DA");}}
 // off-screen pointers
 if(sx(XS)-RS*s>W)lbl(`सूर्य · Sun → ${inr(XS-RS-D)} km to go`,W-10,cy+62,"#FFD166","right",14);
 if(sx(0)<-20)lbl(`← पृथ्वी · Earth ${inr(D)} km behind`,10,cy+62,"#BFD3FF","left",14);
 // light pulse
 {const g=x.createLinearGradient(tx-70,0,tx,0);g.addColorStop(0,"rgba(255,243,176,0)");g.addColorStop(1,"rgba(255,243,176,.9)");x.strokeStyle=g;x.lineWidth=3;x.beginPath();x.moveTo(tx-70,cy);x.lineTo(tx,cy);x.stroke();x.fillStyle="#FFF8D8";x.beginPath();x.arc(tx,cy,4,0,7);x.fill();lbl("प्रकाश · light",tx,cy-14,"#FFF3B0","center",13);}
 // minimap: the whole trip, Earth to Sun
 const m0=40,m1=W-40,my=H-22,mx=X=>m0+(m1-m0)*Math.min(1,X/XS);x.fillStyle="rgba(3,6,22,.8)";x.fillRect(0,H-48,W,48);
 x.strokeStyle="rgba(200,210,255,.5)";x.lineWidth=2;x.beginPath();x.moveTo(m0,my);x.lineTo(m1,my);x.stroke();
 x.fillStyle="#2D63B8";x.beginPath();x.arc(m0,my,4,0,7);x.fill();x.fillStyle="#FFC24A";x.beginPath();x.arc(m1,my,7,0,7);x.fill();
 x.fillStyle="#D8D4CC";x.fillRect(mx(XM)-0.5,my-7,1.5,14);lbl("Moon",mx(XM)+5,my+16,"#E8E4DA","left",12);lbl("Sun",m1,my-12,"#FFD166","center",12);lbl("Earth",m0,my-10,"#BFD3FF","center",12);
 x.fillStyle="#FFF3B0";x.beginPath();x.moveTo(mx(D),my-5);x.lineTo(mx(D)-5,my-13);x.lineTo(mx(D)+5,my-13);x.fill();
 const t=D/CK,mm=Math.floor(t/60),ss=t-mm*60;
 $("#jclock").innerHTML=`Travelled <b>${inr(D)} km</b> · light time ${mm?mm+" min ":""}${ss.toFixed(mm?0:1)} s<br>= ${inr(D/(2*RE_))} Earths in a row · by car at 100 km/h: ${carTime(D)}`;}
let last=0;function frame(ts){const dt=last?Math.min(0.1,(ts-last)/1000):0;last=ts;
 if(play){D+=dt*CK*(+$("#j-speed").value);if(D>=XS-RS){D=XS-RS;setPlay(false);}}
 if(play||!last||frame.dirty){draw();frame.dirty=false;}requestAnimationFrame(frame);}
function setPlay(p){play=p;$("#j-play").setAttribute("aria-pressed",p);$("#j-pause").setAttribute("aria-pressed",!p);}
$("#j-play").onclick=()=>{if(D>=XS-RS)D=0;setPlay(true);};$("#j-pause").onclick=()=>setPlay(false);
$("#j-home").onclick=()=>{setPlay(false);D=0;frame.dirty=true;};
$("#j-moon").onclick=()=>{setPlay(false);D=XM-RM-W*0.25/((W<600?10:14)/(2*RE_));frame.dirty=true;};
$("#j-sun").onclick=()=>{setPlay(false);D=XS-RS-W*0.5/((W<600?10:14)/(2*RE_));frame.dirty=true;};
if(document.fonts)document.fonts.ready.then(()=>{frame.dirty=true;});requestAnimationFrame(frame);
}
// same size in the sky
const ec=$("#ecv");if(ec){const x=ec.getContext("2d");
 function drawE(){const d=+$("#e-moon").value,ds=+$("#e-sun").value*1e6;const tm=2*Math.atan(1737.4/(d-6371))/D2R*60,ts=2*Math.atan(696000/ds)/D2R*60;
  const S=ec.width,c=S/2,rs=S*0.3,rm=rs*tm/ts;x.clearRect(0,0,S,S);x.fillStyle="#030616";x.fillRect(0,0,S,S);
  const total=rm>=rs;
  if(total){const g=x.createRadialGradient(c,c,rs*0.9,c,c,rs*2.1);g.addColorStop(0,"rgba(235,240,255,.9)");g.addColorStop(0.35,"rgba(190,205,255,.35)");g.addColorStop(1,"rgba(150,170,255,0)");x.fillStyle=g;x.beginPath();x.arc(c,c,rs*2.1,0,7);x.fill();}
  else{const g=x.createRadialGradient(c,c,rs*0.2,c,c,rs*1.3);g.addColorStop(0,"#FFF4C8");g.addColorStop(0.75,"#FFC24A");g.addColorStop(0.77,"#F59A2A");g.addColorStop(1,"rgba(240,138,28,0)");x.fillStyle=g;x.beginPath();x.arc(c,c,rs*1.3,0,7);x.fill();}
  x.fillStyle="#05060C";x.beginPath();x.arc(c,c,rm,0,7);x.fill();
  $("#e-out").innerHTML=`Moon ${tm.toFixed(1)}′ wide · Sun ${ts.toFixed(1)}′ wide<br><b style="color:${total?"#8FB8FF":"#FFB347"}">${total?"खग्रास · total eclipse: the Moon covers the whole Sun and the corona shows":"कंकणाकृती · annular eclipse: a ring of sunlight stays around the Moon"}</b>`;
  $("#e-mo").textContent=inr2(d)+" km";}
 const inr2=n=>Math.round(n).toLocaleString("en-IN");
 ["#e-moon","#e-sun"].forEach(q=>$(q).addEventListener("input",drawE));drawE();}
}

})();
