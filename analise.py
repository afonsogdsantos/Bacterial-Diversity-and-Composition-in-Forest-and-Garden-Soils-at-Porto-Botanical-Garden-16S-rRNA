"""Reanálise das contagens publicadas pela FCUP. Executar com python analise.py."""
from pathlib import Path
import csv
from itertools import combinations
import numpy as np
from scipy.stats import hypergeom
from scipy.spatial.distance import pdist, squareform
from sklearn.manifold import smacof
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'resultados'
OUT.mkdir(exist_ok=True)
def save(file, header, rows):
    with (OUT / (file+'.tsv')).open('w', encoding='utf-8', newline='') as f:
        writer=csv.writer(f, delimiter='\t')
        writer.writerow(header)
        writer.writerows(rows)

with (ROOT/'abundancias.tsv').open(encoding='utf-8') as f:
    data=list(csv.DictReader(f, delimiter='\t'))
tax=[r['tax'].split(';') for r in data if not r['tax'].startswith('Unclassified')]
assert len(set(t[-1] for t in tax))==len(tax)
def counts(col):
    return np.array([int(float(r[col])) for r in data if not r['tax'].startswith('Unclassified')])
def total(col):
    return sum(int(float(r[col])) for r in data)
# Correção aceite no artigo para 2026: 07 = SJ5 (excluída), 08 = SF4.
# Chaves estáveis. O nome da biblioteca nunca determina a seleção numérica.
names=['SF1','SF2','SF3','SJ1','SJ3','SJ4','SF4 · 10','SF6 · 20','SJ4 · 10','SJ4 · 20','SF4 · 20']
ids=['barcode%02d_2025'%i for i in [1,2,3,4,6,7]]+['barcode%02d_2026'%i for i in [3,10,1,6,8]]
labels=[str(25 if i<6 else 26)+'  '+n for i,n in enumerate(names)]
qc={f'barcode{i:02}_2026' for i in [2,4,5,7]}
def audit(col):
    a=counts(col)
    reason=('QC' if col in qc else 'controlo' if col=='barcode08_2025' else
            'sem metadados' if col in ['barcode18_2025','barcode20_2025'] else
            'sem retidas' if not (a>1).any() else 'solo')
    if reason=='solo':
        assert col in ids
    return [col,reason,total(col),total(col)-a.sum(),(a==1).sum(),
            a[a>1].sum() if reason in ('solo','controlo','sem retidas') else 'NA']
save('auditoria',['barcode','destino','total','nao_classificadas','unicas','retidas'],
     [audit(c) for c in data[0] if c.startswith('barcode')]+[['barcode05_2025','sem coluna']+['NA']*4])
M=counts('barcode08_2025')
save('controlo',['genero','n','percentagem'],[(tax[j][-1],M[j],100*M[j]/M[M>1].sum()) for j in np.argsort(-M) if M[j]>1])
X=np.stack([counts(c) for c in ids])
def metrics(k):
    b=np.where(X>=k,X,0)
    p=b/b.sum(1,keepdims=True)
    s=(b>0).sum(1)
    h=-(p*np.log(np.where(p>0,p,1))).sum(1)
    d=squareform(pdist(p,'braycurtis'))
    j=squareform(pdist(b>0,'jaccard'))
    return b,p,s,h,d,j
sensitivity=[]
for k in (1,2,3):
    b,p,s,h,d,j=metrics(k)
    save('alpha_min'+str(k),['barcode','biblioteca','n','riqueza','shannon','pielou'],
         zip(ids,labels,b.sum(1),s,h,h/np.log(s)))
    save('pares_min'+str(k),['a','b','bray','jaccard','comuns'],
         [(ids[u],ids[v],d[u,v],j[u,v],sum((b[u]>0)&(b[v]>0))) for u,v in combinations(range(len(b)),2)])
    sensitivity.append([k,b.sum(),(b.sum(0)>0).sum(),s[6],s[7],d[8,9],j[8,9],d[6,10]])
save('sensibilidade',['minimo','leituras','generos','SF4_10','SF6_20','BC_SJ4','J_SJ4','BC_03_08'],sensitivity)
B,P,S,H,D,J=metrics(2)
N=B.sum(1)
assert (N.sum(),(B.sum(0)>0).sum(),len(B))==(23667,372,11)
# Probabilidade de observar cada género pelo menos uma vez sem reposição.
def rare(a,m):
    return hypergeom.sf(0,a.sum(),a,m).sum()
m=int(min(N[8:10]))
assert abs(rare(B[9],m)-170.786706)<1e-5
# Efeito de omitir cada biblioteca de 2026 no total de géneros exclusivos.
a=B[:6].sum(0)>0
omissions=[]
for i in [None,*range(6,11)]:
    z=B[[l for l in range(6,11) if l!=i]].sum(0)>0
    omissions.append([ids[i] if i!=None else 'nenhuma',sum(a|z),sum(a&z),sum(a&~z),sum(~a&z)])
save('omissoes',['omitida','uniao','comuns','so25','so26'],omissions)
common=(B[8]>0)&(B[9]>0)
# Uma unidade por local em 2025. Não são testes de hipótese.
with (OUT/'resumo.txt').open('w', encoding='utf-8') as f:
    for label,idx in [('floresta',[0,1,2]),('jardim',[3,4,5])]:
        v=[D[i,j] for i,j in combinations(idx,2)]
        print(label,S[idx].mean(),H[idx].mean(),list(map(float,v)),np.mean(v),file=f)
    print('Entre ambientes 2025',D[:3,3:6].mean(),file=f)
    print('SJ4 e massa relativa dos géneros comuns',P[8:10,common].sum(1),file=f)
    print('SJ4 riqueza esperada',rare(B[9],m),file=f)
    print('Totais 2025 e 2026',sum(N[:6]),sum(N[6:]),file=f)
    print('Distâncias BC08',D[-1],file=f)
# NMDS independente sobre a matriz de Bray–Curtis, Stress-1 normalizado.
xy,stress=smacof(D,metric=False,n_components=2,n_init=64,random_state=26,
                 normalized_stress=True,max_iter=1500,eps=1e-8,n_jobs=1)
save('nmds',['barcode','eixo1','eixo2','stress1'],zip(ids,*xy.T,[stress]*len(ids)))
print('Stress',stress, 'Riqueza SJ4',rare(B[9],m))
# Figuras dimensionadas para uma coluna do modelo da FCUP.
teal,orange,ink='#00776D','#BD5323','#203B57'
colors=[teal]*3+[orange]*3+[teal]*2+[orange]*2+[teal]
plt.rcParams.update({'font.size':8.7,'text.color':ink,'axes.labelcolor':ink,
 'axes.edgecolor':'#B7C7D1','axes.spines.top':False,'axes.spines.right':False,
 'xtick.color':ink,'ytick.color':ink,'xtick.major.size':0,'ytick.major.size':0,
 'axes.axisbelow':True,'legend.frameon':False,'axes.unicode_minus':False})
def fmt(x,n=2):
    return f'{x:.{n}f}'.replace('.',',')
def emit(fig,n):
    n={7:1,1:2,8:3,2:4,3:5,9:6,4:7,5:8,6:9,10:10}[n]
    fig.savefig(OUT/f'fig{n}.png',dpi=340,bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
def bars(ax):
    ax.set_yticks(range(11),labels)
    ax.set_ylim(10.55,-.55)
    ax.axhline(5.5,color='#8498A8',lw=.65)
    ax.spines['left'].set_visible(False)
    ax.tick_params(pad=4)
fig,ax=plt.subplots(figsize=(4.15,2.88))
bars(ax)
raw=np.array([total(c) for c in ids])
ax.barh(range(11),raw,color='#D6E2EB',height=.76,label='Na tabela')
ax.barh(range(11),N,color=ink,height=.45,label='Retidas')
for i,v in enumerate(N):
    ax.text(raw[i]+250,i,f'{100*v/raw[i]:.1f} %'.replace('.',','),va='center',fontsize=8)
ax.set_xlim(0,24900)
ax.set_xticks(np.arange(5)*5000,['0','5','10','15','20'])
ax.set_xlabel('Leituras (milhares)')
ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.46,1),borderaxespad=0)
emit(fig,1)
fig,ax=plt.subplots(figsize=(4,3.55))
ax.set_aspect('equal')
ax.plot(*xy[8:10].T,lw=1,color=orange)
ax.plot(*xy[[6,10]].T,lw=1,color=teal)
offsets=[(7,-10),(-9,6),(9,-2),(5,-1),(-6,6),(-4,7),(-5,-12),(0,8),(-5,-12),(-6,4),(7,6)]
for i,(x,y) in enumerate(xy):
    ax.scatter(x,y,c=colors[i],s=37,marker='o' if i<6 else '^',ec='white',linewidth=.6,zorder=3)
    dx,dy=offsets[i]
    ax.annotate(names[i],(x,y),xytext=(dx,dy),textcoords='offset points',ha='left' if dx>0 else 'right' if dx<0 else 'center',color=colors[i],fontsize=8)
ax.set(xlim=(-1.28,1.35),ylim=(-.68,1.34),xlabel='nMDS 1',ylabel='nMDS 2')
ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:fmt(x,1)))
ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:fmt(x,1)))
ax.grid(color='#e5edf1',lw=.55)
ax.text(.02,.96,'Stress = '+fmt(stress,3),transform=ax.transAxes,va='top')
emit(fig,2)
fig,ax=plt.subplots(figsize=(4,3.88))
ax.imshow(D,cmap='Blues',vmin=0,vmax=.8)
ax.set_yticks(range(11),labels,fontsize=8)
ax.set_xticks(range(11),range(1,12),fontsize=8)
ax.xaxis.tick_top()
for i in range(11):
    for j in range(11):
        ax.text(j,i,fmt(D[i,j])[1:] if i!=j else '–',fontsize=7.6,ha='center',va='center',color='white' if D[i,j]>.44 else ink)
ax.axvline(5.5,color='white',lw=1.6)
ax.axhline(5.5,color='white',lw=1.6)
emit(fig,3)
palette=['#21647A','#D5843A','#4DA89C','#8B7199','#C5AC54','#E1E7EC']
for pos,num,level in [(2,4,'filo'),(-1,5,'genero')]:
    cats=np.array([t[pos] for t in tax])
    groups=sorted(set(cats),key=lambda c:(-P[:,cats==c].sum(),c))
    matrix=np.stack([P[:,cats==c].sum(1) for c in groups])
    save(level,['taxon']+ids,([c]+list(row*100) for c,row in zip(groups,matrix)))
    fig,ax=plt.subplots(figsize=(4.13,2.8))
    bars(ax)
    left=np.zeros(11)
    for k,row in enumerate([*matrix[:5],matrix[5:].sum(0)]):
        ax.barh(range(11),row*100,left=left,color=palette[k],height=.76)
        left+=row*100
    ax.set_xlim(0,100)
    ax.set_xticks([0,25,50,75,100],['0','25','50','75','100 %'])
    keys=[Patch(facecolor=c,label=l) for c,l in zip(palette,groups[:5]+['Outros'])]
    lg=ax.legend(handles=keys,loc='lower center',bbox_to_anchor=(.4,1),ncol=3,fontsize=8,handlelength=1,handletextpad=.4,columnspacing=.8,borderaxespad=.3)
    for label in lg.get_texts()[:-1]:
        label.set_style('italic')
    emit(fig,num)

fig,axes=plt.subplots(2,1,figsize=(4.2,3.98),layout='constrained')
curves=[]
pairs=[]
for ax,(i,j),name,colour in zip(axes,[(6,10),(8,9)],['SF4','SJ4'],[teal,orange]):
    both=(B[i]>0)&(B[j]>0)
    n0=min(N[i],N[j])
    pairs.append([name,S[i],S[j],both.sum(),P[i,both].sum(),P[j,both].sum(),D[i,j],J[i,j],n0,rare(B[i],n0),rare(B[j],n0)])
    ax.axvline(n0,color='#8B99A5',linestyle='--',linewidth=.9)
    for k,color in [(j,ink),(i,colour)]:
        xx=sorted(set([1,25,n0,*range(50,int(N[k]),50),N[k]]))
        yy=[rare(B[k],n) for n in xx]
        curves.extend([(ids[k],n,y) for n,y in zip(xx,yy)])
        ax.plot(xx,yy,c=color,lw=1.8,label=names[k]+' ng')
        for n in {N[k],n0}:
            v=rare(B[k],n)
            ax.scatter(n,v,c=color,s=19,zorder=3)
            shift=(5,6) if k==j and n==n0 and i==6 else (6,-11) if n==n0 else (-6,6)
            ax.annotate(fmt(v,1 if v%1 else 0),(n,v),xytext=shift,textcoords='offset points',color=color)
    ax.set(ylabel='Géneros esperados',ylim=(0,170 if i==6 else 260),xlim=(0,N[j]*1.08))
    ticks=[0,500,1182,1600,2090] if i==6 else [0,1450,3000,4000,5157]
    ax.set_xticks(ticks,[str(x) for x in ticks])
    ax.legend(loc='lower right',fontsize=8)
    ax.grid(axis='y',color='#e5edf1')
axes[1].set_xlabel('Leituras por preparação')
emit(fig,6)
save('rarefacao',['barcode','n','esperanca'],curves)
save('preparacoes',['solo','S10','S20','comuns','fracao10','fracao20','bray','jaccard','profundidade','E10','E20'],pairs)
assert abs(pairs[0][-1]-132.133113)<1e-5
assert omissions[0][1:]==[372,206,104,62]
assert sum(M[M>1])==10222

# Análise exploratória de 2025. Cada partição sem rótulos aparece uma vez.
def contrast(dist,g):
    within,between=[],[]
    for i,j in combinations(range(6),2):
        (within if (i in g)==(j in g) else between).append(dist[i,j])
    return np.mean(between)-np.mean(within)
rows=[]
for k in (1,2,3):
    bk,pk,sk,hk,dk,jk=metrics(k)
    for met,dist in [('Bray',dk),('Jaccard',jk)]:
        splits=[(0,*pair) for pair in combinations(range(1,6),2)]
        values=np.array([contrast(dist,g) for g in splits])
        for g,v in zip(splits,values):
            rows.append([k,met,'+'.join(names[z] for z in g),v,np.mean(values>=v-1e-12)])
save('particoes',['minimo','metrica','grupo_com_SF1','contraste','cauda_superior'],rows)
# Referência fixa de seis solos, sem usar 2026 para definir o perfil de 2025.
proximity=[]
for i in [6,10,7,8,9]:
    for met,dist in [('Bray',D),('Jaccard',J)]:
        f=dist[i,:3].mean()
        g=dist[i,3:6].mean()
        diffs=[np.delete(dist[i,:3],a).mean()-np.delete(dist[i,3:6],b).mean()
               for a in range(3) for b in range(3)]
        proximity.append([names[i],met,f,g,f-g,min(diffs),max(diffs)])
save('referencias2025',['biblioteca','metrica','media_F','media_J','F_menos_J','min_2x2','max_2x2'],proximity)
# Origem da diferença de riqueza e sensibilidade ao limiar a profundidade fixa.
rarecheck=[]
for i,j in [(6,10),(8,9)]:
    for k in (1,2,3):
        q=metrics(k)[0]
        m=min(metrics(3)[0].sum(1)[[i,j]])
        rarecheck.append([names[i][:3],k,m,rare(q[i],m),rare(q[j],m),rare(q[j],m)-rare(q[i],m)])
save('riqueza_pares',['solo','minimo','n','esperada10','esperada20','diferenca'],rarecheck)
# Fração de cada contribuição para a distância entre proporções.
contrib=[]
for u,v in [(6,10),(8,9),(3,4),(3,5),(4,5)]:
    terms=abs(P[u]-P[v])/2
    assert np.isclose(terms.sum(),D[u,v])
    for g in np.argsort(-terms):
        if terms[g]>0:
            contrib.append([ids[u],ids[v],tax[g][-1],P[u,g],P[v,g],terms[g],100*terms[g]/D[u,v]])
save('contribuicoes',['a','b','genero','p_a','p_b','parcela_BC','percentagem_BC'],contrib)
# Cinco géneros dominantes (definidos no limiar principal, nas 11 bibliotecas):
# médias e extremos por ambiente em 2025, com os três limiares.
def ordenar_generos(proporcoes):
    # Mesma regra da Figura 8. Em caso de empate, ordenar pelo nome.
    medias = 100 * proporcoes.mean(axis=0)
    ordem = sorted(np.flatnonzero(medias > 0), key=lambda g: (-medias[g], tax[g][-1]))
    return ordem, medias

top = ordenar_generos(P)[0][:5]
classificacao = []
dominantes=[]
for k in (1,2,3):
    pk=metrics(k)[1]
    ordem, medias = ordenar_generos(pk)
    for posicao, g in enumerate(ordem, 1):
        classificacao.append([k, posicao, tax[g][-1], medias[g]])
    for g in top:
        f,j=100*pk[:3,g],100*pk[3:6,g]
        dominantes.append([k,tax[g][-1],f.mean(),j.mean(),f.mean()-j.mean(),
                           f.min(),f.max(),j.min(),j.max()])
save('classificacao_generos', ['minimo', 'posicao', 'genero', 'media_percentual_11_bibliotecas'], classificacao)
save('dominantes',['minimo','genero','media_F','media_J','F_menos_J',
                   'min_F','max_F','min_J','max_J'],dominantes)
# A direção de cada diferença não muda com o limiar.
assert (np.sign(np.array([r[4] for r in dominantes]).reshape(3,5))==np.sign([r[4] for r in dominantes[5:10]])).all()
save('balanco',['ano','iniciais','sem_classificacao','unicas','retidas'],
     [(year,raw[ix].sum(),raw[ix].sum()-X[ix].sum(),X[ix].sum()-N[ix].sum(),N[ix].sum())
      for year,ix in [(2025,slice(0,6)),(2026,slice(6,None))]])
# Posições locais relativas a uma origem comum, projeção equiretangular.
fig,ax=plt.subplots(figsize=(4.3,3.8))
with (ROOT/'locais.tsv').open(encoding='utf-8') as file:
    sites=list(csv.DictReader(file,delimiter='\t'))
for row in sites:
    year,site=row['Ano'],row['Solo']
    y=111195*(float(row['Latitude'])-41.152)
    x=111195*np.cos(np.deg2rad(41.153))*(float(row['Longitude'])+8.644)
    color=teal if site.startswith('SF') else orange
    ax.scatter(x,y,s=48,marker='o' if year=='2025' else '^',edgecolors=color,
               facecolors='white' if site in ['SJ2','SF5','SJ5'] else color,zorder=3)
    dx,dy={'SF1':(-6,0),'SJ3':(-4,7),'SJ2':(6,-2),'SF4':(-7,1),'SJ5':(-6,2)}.get(site,(6,2))
    ax.annotate(site,(x,y),textcoords='offset points',xytext=(dx,dy),ha='right' if dx<0 else 'left',va='center',color=color)
ax.set(xlim=(12,201),ylim=(0,205),xlabel='Distância para leste (m)',ylabel='Distância para norte (m)')
ax.set_aspect('equal')
ax.grid(color='#DFE8ED')
emit(fig,7)
# Resposta da riqueza e da equitabilidade na campanha de 2025.
fig,axes=plt.subplots(1,2,figsize=(4.25,2.38),layout='constrained')
for ax,vec,title,lim in zip(axes,[S[:6],H[:6]/np.log(S[:6])],['Géneros','Equitabilidade'],[205,1]):
    ax.barh(range(6),vec,color=colors[:6],height=.62)
    ax.set_yticks(range(6),names[:6])
    ax.invert_yaxis()
    ax.set_xlim(0,lim)
    ax.set_title(title,fontsize=9)
    ax.set_xticks([])
    for i,v in enumerate(vec):
        ax.text(v-.03*lim,i,fmt(v,0 if lim>1 else 3),color='white',ha='right',va='center',weight='bold',fontsize=8)
    ax.spines[['left','bottom']].set_visible(False)
emit(fig,8)
fig,ax=plt.subplots(figsize=(4.25,2.65))
ax.axvline(0,color='#9CAAB5',lw=1)
for i,r in enumerate(proximity):
    y=i//2+(-.13 if i%2==0 else .13)
    ax.plot(r[-2:],[y,y],color=ink if i%2==0 else orange,lw=1.6)
    ax.scatter(r[4],y,color=ink if i%2==0 else orange,s=25,marker='o' if i%2==0 else 'D',label=('Bray–Curtis' if i==0 else 'Jaccard') if i<2 else None)
ax.set_yticks(range(5),[r[0] for r in proximity[::2]])
ax.set_ylim(4.5,-.5)
ax.set_xlim(-.4,.4)
ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:fmt(x,1)))
ax.set_xlabel('Mais perto da floresta     |     Mais perto do jardim',fontsize=8)
ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,1.01))
ax.grid(axis='x',color='#DFE8ED')
emit(fig,9)
fig,ax=plt.subplots(figsize=(4,2.3))
order=[0,1,5,2,3,4]
for y,j in enumerate(order):
    z=omissions[j][-1]
    ax.barh(y,z,color=ink if j==0 else colors[j+5],height=.6)
    ax.text(z+1,y,str(z),va='center')
ax.set_yticks(range(6),['Nenhuma']+[names[j+5] for j in order[1:]])
ax.set_xlim(0,70)
ax.set_xticks([0,20,40,60])
ax.invert_yaxis()
ax.set_xlabel('Géneros exclusivos de 2026')
emit(fig,10)

assert all(abs(r[-1]-.1)<1e-8 for r in rows if r[2]=='SF1+SF2+SF3')
assert np.allclose([r[-1] for r in rarecheck],[-17.18,1.48,19.56,-2.72,50.54,53.22],atol=.01)
assert all(r[-1]<0 for r in proximity[:6])
print('Verificações concluídas. Resultados em',OUT)
