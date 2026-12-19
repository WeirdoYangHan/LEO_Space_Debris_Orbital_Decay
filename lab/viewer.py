import numpy as np,json
from pathlib import Path
root=Path(__file__).resolve().parent
from scipy.interpolate import CubicHermiteSpline
load=lambda name:np.loadtxt(root/'results'/(name+'.csv'),skiprows=1,delimiter=',')
a,b=load('table'),load('rk4_120')
t=np.linspace(0,a[-1,0],8641)
xyz=CubicHermiteSpline(a[:,0],a[:,1:4],a[:,4:7])(t)
rows=np.column_stack([xyz/6371000,(np.linalg.norm(xyz,axis=1)-6371000)/1000,np.interp(t,b[:,0],b[:,7])/1000,t/86400]).round(7)
page="""<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>低軌碎片｜軌道衰減</title>
<style>body{margin:0;background:#071729;color:#e4f4ff;font:16px sans-serif;text-align:center}canvas{width:min(100%,1280px);display:block;margin:auto}input{width:50%}button,select{background:#15304b;color:white;padding:9px 14px;border-radius:6px;border:1px solid #36607e}</style>
<canvas width="1280" height="720" id="screen"></canvas>
<button id="play">暫停</button> <input id="seek" type="range" min="0" max="8640" value="0"> <select id="rate"><option value="240">36 秒</option><option value="60">144 秒</option><option value="10">慢速</option></select> <button id="angle">切換視角</button>
<p style="line-height:1.8;padding:0 12px">軌跡取自預先計算的模擬資料。右圖比較 DOP853 與 RK4（步長 120 秒），各曲線到達 120 km 即停止。<br><a style="color:#51dec7" href="Decay_3D.mp4">觀看 MP4 影片</a></p>
<script>
let data=DATA, c=screenX===undefined?null:document.querySelector('canvas').getContext('2d'),view=0,n=0,go=true,last=0;
const orange='#ff9962',mint='#51dec7',white='#eef6ff',gray='#a3bdd3',pi=Math.PI;
function text(s,x,y,size,color=white){c.fillStyle=color;c.font=size+'px "Noto Sans CJK TC",sans-serif';c.fillText(s,x,y)}
function line(pts,col,width=1){c.beginPath();for(let p of pts)c.lineTo(...p);c.strokeStyle=col;c.lineWidth=width;c.stroke()}
function dot(x,y,r,col){c.beginPath();c.arc(x,y,r,0,2*pi);c.fillStyle=col;c.fill()}
function proj([x,y,z]){let t=view?-.18:.48,b=view?0:.75;let u=x*Math.cos(b)-y*Math.sin(b),v=y*Math.cos(b)+x*Math.sin(b);return [306+209*u,369-209*(z*Math.cos(t)+v*Math.sin(t)),v*Math.cos(t)-z*Math.sin(t)]}
function visible(p){return p[2]>=0||Math.hypot(p[0]-306,p[1]-369)>209}
function draw(i){
 c.fillStyle='#071729';c.fillRect(0,0,1280,720);
 text('LEO    /    ORBITAL DECAY',53,48,19,mint);
 text('低軌碎片的軌道衰減',50,101,38);
 text('高度  /  km',620,101,28)
 let g=c.createRadialGradient(225,270,10,306,369,210);g.addColorStop(0,'#2a7098');g.addColorStop(.95,'#0b263f');g.addColorStop(1,'#3887ab');dot(306,369,209,g)
 for(let m=-6;m<12;m++){
 let pts=[];for(let k=0;k<=160;k++){
 let lon=m<0?k*pi/80:m*pi/6+data[i][5]*86400*7.292115e-5,lat=m<0?(m+3)*pi/7:(k/160-.5)*pi;
 let p=proj([Math.cos(lat)*Math.cos(lon),Math.cos(lat)*Math.sin(lon),Math.sin(lat)])
 if(p[2]>0)pts.push(p.slice(0,2));else{line(pts,'#396687');pts=[]}
 }line(pts,'#396687')}
 for(let j=Math.max(1,i-94);j<=i;j++){
 let p=proj(data[j-1]),q=proj(data[j]);if(visible(q))line([p,q],orange,2)}
 let s=proj(data[i]);if(visible(s)){dot(s[0],s[1],11,'#ff98624d');dot(s[0],s[1],5,'white')}
 text('DOP853  ·  '+(visible(s)?'碎片可見':'地球背面遮蔽'),155,638,19,orange)
 for(let k=0;k<=4;k++){let y=510-k*85;line([[687,y],[1215,y]],'#29445f');text((120+k*35)+'',624,y+6,16,gray)}
 for(let k=0;k<=6;k++)text(k+' d',678+k*88,542,16,gray)
 for(let j of [4,3]){let color=j==3?orange:mint,pts=[];for(let k=0;k<=i;k+=2){if(j===4&&data[k][5]>LIMIT)break;pts.push([687+data[k][5]*88,510-(data[k][j]-120)*340/140])}
 if(j===4&&data[i][5]>=LIMIT)pts.push([687+LIMIT*88,510]);line(pts,color,3);dot(...pts.at(-1),5,color);text((j===3?'DOP853   ':'RK4   120 s   ')+(j===4&&data[i][5]>=LIMIT?'已達 120 km':data[i][j].toFixed(1)+' km'),620+(j-3)*300,593,21,color)}
 text('第 '+data[i][5].toFixed(3)+' 天     ·     '+(data[i][5]<LIMIT?'兩組由同一圓軌道出發':'RK4 提早約 22.4 小時抵達門檻'),620,645,21)
 text('分段指數大氣    /    地球共轉    ·    初始高度 250 km    ·    傾角 51.6°    ·    B = 50 kg/m²    ·    終點 120 km',53,696,17,gray)
 seek.value=i}
function loop(t){if(go&&last){n=Math.min(8640,n+Math.min(100,t-last)*rate.value/1000);draw(Math.round(n));if(n>=8640){go=false;play.innerText='重播'}}last=t;requestAnimationFrame(loop)}
play.onclick=()=>{if(n>=8640)n=0;go=!go;play.innerText=go?'暫停':'播放'};seek.oninput=()=>{n=+seek.value;draw(n)};angle.onclick=()=>{view=1-view;draw(Math.round(n))};draw(0);requestAnimationFrame(loop)
</script>"""
(root.parent/'docs').mkdir(exist_ok=True)
(root.parent/'docs'/'index.html').write_text(page.replace('LIMIT',str(b[-1,0]/86400)).replace('DATA',json.dumps(rows.tolist())),encoding='utf8')
