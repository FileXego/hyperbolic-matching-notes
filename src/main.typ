#let ink=rgb("#153449")
#let jade=rgb("#006e67")
#let ash=rgb("#536d7d")
#let mint=rgb("#eaf6f3")
#let pale=rgb("#f1f5f8")
#let ochre=rgb("#924320")
#set document(title:"双曲匹配 XVI · 分组矩与等权耦合",author:"研究记录")
#set page(paper:"a4",margin:(x:21mm,top:23mm,bottom:22mm),
 header:context [#set text(size:8.6pt,fill:ash,weight:"bold")
 #text(fill:jade)[SPECTRAL GEOMETRY]   /   RESEARCH NOTE XVI #h(1fr) 双曲匹配　·　固定亏格
 #v(1pt)#line(length:100%,stroke:.6pt+rgb("#bfd6d9"))],
 footer:context [#line(length:100%,stroke:.6pt+rgb("#bfd6d9"))
 #set text(size:8.6pt,fill:ash)
 2027.01.01　 /　研究稿　·　未经同行评审 #h(1fr) 分组矩与等权耦合　　 #text(fill:jade,weight:"bold")[#counter(page).display("01")]])
#set text(font:("Libertinus Serif","Noto Serif CJK SC"),size:11.9pt,lang:"zh",fill:ink)
#set par(leading:9.6pt,justify:true,spacing:12pt)
#show math.equation.where(block:true):set block(above:9pt,below:9pt)
#let sans=("DejaVu Sans","Noto Sans CJK SC")
#let title(n,nm,t)=[#text(font:sans,size:10pt,weight:"bold",fill:jade)[#n　 /　#nm]
#v(1pt)
#text(font:sans,size:19pt,weight:"bold")[#t]
#v(5pt)]
#let sub(t)=block(above:16pt,below:10pt)[#text(font:sans,fill:jade,size:12pt,weight:"bold")[#t]]
#let boxx(body,warn:false)=block(width:100%,inset:10pt,above:9pt,below:9pt,fill:if warn {rgb("#fdf1e7")} else {mint},stroke:(left:2pt+if warn {ochre} else {jade}))[#body]
#let tbl(col,..args)=block(above:8pt,below:8pt)[#set text(size:9.7pt,font:sans)
#table(columns:col,align:(x,y)=>if x==0 {left} else {right},inset:(x:5pt,y:4pt),stroke:none,fill:(x,y)=>if y==0 {ink} else if calc.odd(y) {pale} else {white},..args.pos().enumerate().map(((i,c))=>if i < col.len() {text(fill:white,weight:"bold",c)}else{c}))]
#let E=math.bb("E")
#let P=math.bb("P")
#let KL=math.op("KL")
#let Law=math.op("Law")
#let diag=math.op("diag")
#let tr=math.op("tr")
#let Var=math.op("Var")
#let av=math.op("av")
#let id=math.op("Id")
#let rank=math.op("rank")
#let span=math.op("span")
#let cov=math.op("Cov")
#let Sym=math.op("Sym")
#let Lip=math.op("Lip")
#let He=math.op("He")
#let prox=math.op("prox")
#let hs=math.op("HS")
#let op=math.op("op")
#title("01","双曲匹配 XVI　/　研究结论","给每个标签多记一个能量档")
给定一段谱窗，要保留多少阶的联合矩，才不会丢掉平方运输费用的主项？第 XV 稿用高斯密度的全部系数作估计，给出 $O((log m)^5)$ 的充分阶数。本稿用可显式构造的多项式概率核，直接控制替换标签的均方位移。
#boxx[*结论*　令 $R=log m$。仅有半径截除时，任取缓慢发散的 $u(R)$，总阶 $O(u R^(9/4))$ 已足够。若已满足第 XIII 稿的加权能量条件，再给每个标签记一个能量档，保留各档内 $O(u R)$ 阶联合矩就足够。后一种观测多了分组信息，两种阶数不能脱离条件直接比较。]
#sub[研究对象和原题的关系]
在面积为 $A$ 的闭双曲曲面上取归一化面积 $U$ 及相应实正交归一基 $e_i$。原题要求长测地线与短窗中各个驻波质量测度匹配，每个编号使用概率恰为 $1/m$。按前稿，在起点 $n$、窗长 $m=floor(n^alpha)$ 和 $T=sqrt(pi A n)$ 下写
$ V_(i k)=sqrt(T/lambda_k) integral e_i^2 e_k dif U, quad X_i=V_i bold(1)_(|V_i|<=R), quad p=ceil(R^(9/8)). $
$k=1,...,p$ 对应正谱。超径标签置零，保留编号。给定 $q_k ≍ k^(-3/2)$，令 $q_k(1-r_k^2)=theta r_k$，$0<r_k<1$，$-sum_(k>=1)log(1-r_k^2)/2=R$。因此 $theta ≍ R^(-3/2)$，$B=sum_(k>=1)(1-r_k)q_k ≍ R^(-1/2)$。
 
编号 $J$ 均匀，$xi$ 为独立标准高斯，向量按坐标运算。研究目标为
$ P=Law(r X_J+sqrt(theta r) xi), quad gamma=cal(N)(0,diag(q)), quad Delta=W_2^2(P,gamma)=o(B). $
#sub[本稿的两个独立检验]
第 2 至 5 页构造有限阶表示并给出反例。第 6 至 8 页用同一标签的条件分布，直接构造可计算的运输上界。第二个算法无需枚举第一个结果的高阶矩。
#boxx(warn:true)[本稿没有证明原猜想。XII 的几何余项以及原曲面上对所有所需短窗与特征基的控制仍然缺失。后文的数值来自单个离散模型。]
#pagebreak()
#title("02","正多项式核　/　只需要球内的有限阶矩","把矩相同变成可耦合")
#sub[引理 1　球内的多项式平滑]
对 $d$ 维半径 $a$ 的闭球和整数 $l>=1$，存在概率核 $K(x,d y)$，对任何有界可测 $f$，$K f$ 是次数不超过 $2l$ 的多项式，并且
$ sup_(|x|<=a) integral |y-x|^2 K(x,d y)<=C a^2 min(1,d^2/l^2). $
$C$ 是绝对常数。因而两种输入若到 $2l$ 阶的矩一致，平滑后完全相同。经过共同中间分布拼接两次耦合，原分布之间的平方距离至多是上式右边的四倍。
#sub[构造与证明]
可假设 $a=1$。把 $x$ 以等概率提升成 $z=(x,plus.minus sqrt(1-|x|^2))$，落在单位球面 $S^d$。相对球面均匀概率测度，按密度 $P_l(⟨z,w⟩)^2$ 抽样 $w$，再投影到前 $d$ 个坐标。对两个符号平均时，最后坐标的奇次项消失，偶次项还原为多项式，总次数不增加。球面弦长控制投影位移。
 
令 $t=⟨z,w⟩$。均匀测度下其密度正比于 $(1-t^2)^((d-2)/2)$。取正首项的正交归一多项式 $p_k(t)$。对 $k>=1$，乘以 $t$ 后接到 $p_(k+1)$ 的系数是
$ b_k=sqrt(((k+1)(k+d-1))/((2k+d-1)(2k+d+1))). $
这是对称 Jacobi 递推，$d=1$ 时用圆上的余弦基也可验证。取 $k=floor(l/2)+1,...,l$ 共 $h$ 项，用单位化的 $sin(pi j/(h+1))$ 作系数，$j=1,...,h$。所得 $P_l$ 的平方积分为 1。相邻系数乘积之和是 $cos(pi/(h+1))$。由于
$ 4 b_k^2=1-((d-1)(d-3))/((2k+d-1)(2k+d+1)), $
加权后的 $E t>=1-C d^2/l^2$。又有 $|w-z|^2=2(1-t)<=4$。缩放回半径 $a$ 即得。小 $l$ 直接用弦长上界即可。
#boxx[*多块一起使用*　给定一个标签，在每个坐标块上独立施加这样的核。对输出的任意有界测试积分，所得函数在每块内次数至多 $2l_j$，总次数至多 $2 sum l_j$。因此需要同一编号下的跨块混合矩。仅有每块各自的矩不足以确定联合分布。]
#pagebreak()
#title("03","分配次数　/　利用谱衰减","不增加标签信息，先降低充分阶数")
按 $s=1,2,4,...$ 将坐标分成 $[s,2s)$，末块截到 $p$。写 $d_s$ 为块维数。设有确定的正数 $h_s$ 与公共尺度 $D$，使得块内均值向量 $y_s=(r X)_s$ 满足 $|y_s|<=D h_s$。定义
$ A_s=(d_s h_s)^(2/3), quad A_"sum"=sum_s A_s, quad l_s=ceil(L A_s/A_"sum"). $
这里及下文 $A_"sum"$ 表示求和常数。$L>=1$ 是实数预算。由引理 1，块间平方位移直接相加，所得 $tilde(y)$ 满足
$ E |tilde(y)-y|^2 <= C D^2 sum_s (d_s h_s)^2/l_s^2 <= C D^2 A_"sum"^3/L^2. $
总次数至多 $2L+2 ceil(log_2(p+1))$。加回同一份高斯噪声，得到分布 $tilde(P)$，它与 $P$ 的平方运输距离不超过上式。
#sub[情形一　只有半径截除]
此时取 $D=R$。利用 $r_k<=min(1,q_k/theta)$，可以取 $h_s=C min(1,(R/s)^(3/2))$。于是
$ A_"sum" <= C (sum_(s<=R) s^(2/3)+sum_(s>R) R s^(-1/3))=O(R^(2/3)). $
这里两处和式都只遍历二的幂。取 $L=u R^(9/4)$，得到
#boxx[$ W_2^2(P,tilde(P)) <= C R^4/L^2 = O(B/u^2). $
只要 $u -> infinity$，由三角不等式，$Delta=o(B)$ 当且仅当 $W_2^2(tilde(P),gamma)=o(B)$。]
#sub[与第 XV 稿如何比较]
每个 $r_k$ 非零，加噪前后的普通矩之间是按总阶排列的可逆三角变换。Hermite 矩与普通矩也一样。因此这里可以沿用第 XV 稿的数据，避免直接估计远端高斯密度比的平方。该等价针对精确矩，不保证带噪数据反演时的条件数。
 
若只要求平方替换误差至多 $epsilon^2 B$，可取 $u=C/epsilon$。计算维数仍可能很大。球面平滑只保证信息充分，尚未给出从三重积计算目标常数的快速算法。
#pagebreak()
#title("04","加权能量　/　保留一项额外信息","固定精度下，总阶可以正比于对数窗长")
对每个标签计算
$ H_i=sum_(k<=p)(1-r_k)X_(i k)^2, quad M=av_i H_i. $
假设 $M<=C_0 B$。在 XII 的几何归约中，$C_R=D_0+M-sum_(k<=p)(1-r_k) q_k$。若 $D_0>=-o(B)$ 且 $C_R<=o(B)$，就有 $M<=B+o(B)$。这里仅说明条件间的关系，未证明真实曲面的几何输入。
#sub[一个标记究竟多给了什么]
当 $H_i<=B$ 时令 $D_i=sqrt(B)$，其余取不小于 $sqrt(H_i)$ 的最小 $2^j sqrt(B)$，$j$ 为非负整数。因为 $H_i<=R^2$，一共只有 $O(log R)$ 个档，且 $av_i D_i^2<=B+4M$。每档记录
$ T_(j,h)=1/m sum_(i " 满足 " D_i=2^j sqrt(B)) (r X_i)^(⊗ h), quad h=0,1,...,K. $
零阶给档的质量。分母一直为 $m$。不同档占比可以不同，不允许把稀少的档重新赋成与大档相同的总权重。档位依赖标签本身，普通全窗低阶矩一般不能恢复这些分组矩。
#sub[定理 2　替换误差]
在该档里，取 $D=D_i$，第 3 页的半径系数可取为
$ h_s=max_(s<=k<2s, k<=p) r_k/sqrt(1-r_k)
<= C cases((R/s)^(3/4) & s<=R, (R/s)^(3/2) & s>R). $
事实上 $r_k^2/(1-r_k)=q_k r_k (1+r_k)/theta$。低段用 $r_k<=1$，高段再用 $r_k<=q_k/theta$。因此两段对和式的贡献分别至多为常数乘以
$ R^(1/2) sum_(s<=R)s^(1/6), quad R sum_(s>R)s^(-1/3). $
两者都是 $O(R^(2/3))$。以同一份次数预算分别平滑各档，按原质量合并，得到
#boxx[$ W_2^2(P,tilde(P)_L)<= C (B+4M) R^2/L^2, quad K<=2L+2 ceil(log_2(p+1)). $
因此取 $L=u R$，任意 $u -> infinity$ 足以使替换误差为 $o(B)$。若固定 $u$，结论是 $O(B/u^2)$。]
等价地，可先令 $n$ 趋于无穷，再令 $u$ 趋于无穷，检查 $lim_(u -> infinity) limsup_(n -> infinity) W_2(tilde(P)_(u R),gamma)/sqrt(B)=0$。由三角不等式，与原信道归一化距离之差至多为 $C/u$。每个固定精度只需线性阶，但系数总数仍可能非常大。
#pagebreak()
#title("05","反例　/　抽象等权标签","为什么不能只留下远少于 R 阶的矩")
#boxx[*命题 3*　存在绝对常数 $c>0$ 和两列具有相同信道参数的等权标签。它们都满足截除半径及 $M=O(B)$，只有同一个非空档。分组矩直到 $floor(c R)$ 阶都相同，但两个信道输出之间的平方运输距离至少是常数乘 $B$。]
#sub[先构造两个符号分布]
令 $d$ 为偶数，$m=2^d$，$R=d log 2$。第一组取全部 $d$ 位符号各一次。第二组只取一个二元线性子空间 $V$ 对应的符号串，等量重复到 $m$ 个编号。用 $b mapsto (-1)^b$ 转成符号。
 
选取 $delta>0$ 使二元熵 $h_2(delta)<1/2$，例如 $delta=.05$。可选维数 $d/2$ 的 $V$，使其正交补不含重量在 1 至 $floor(delta d)$ 之间的向量。因为均匀选取这样维数的子空间时，一个固定非零向量落在正交补的概率为 $(2^(d/2)-1)/(2^d-1)$。对至多 $2^(d h_2(delta))$ 个向量求并，概率趋零。由符号乘积的正交性，两组所有次数不超过 $floor(delta d)$ 的矩相同。
 
另一方面，以 $V$ 中各点为中心、半径 $floor(delta d)$ 的 Hamming 球至多覆盖全部符号串的 $2^(d(h_2(delta)-1/2))$。所以全体均匀串与 $V$ 上均匀串的每种耦合，都以趋于 1 的概率相差至少 $delta d$ 位。
#sub[把分离放在费用主尺度上]
只用第 $d$ 至 $2 d-1$ 维，其余取零。充分大时这些坐标都包含在 $p$ 内。该块上 $q_k ≍ R^(-3/2)$，$r_k$ 一致远离 0、1。对每个符号 $epsilon_k$ 令
$ r_k X_k=a R^(-3/4) epsilon_k. $
$a$ 是足够大的固定常数。所有标签的 $H_i$ 相同，且 $|X|^2=O(a^2 R^(-1/2))$，满足两个条件。无噪声均值之间的平方距离下界为 $4a^2 R^(-3/2)delta d (1-o(1))$。每组输出到其均值分布在该块上的运输距离至多为 $sqrt(d theta)=O(R^(-1/4))$。选定足够大的 $a$，由三角不等式保留正比例距离。投影不增加运输距离，结论成立。
#boxx(warn:true)[该反例限制的是从有限阶数据统一恢复输出分布的能力。它没有生成双曲曲面的特征基，也没有证明判定单个高斯目标一定需要同样阶数。]
#pagebreak()
#title("06","数值方法　/　条件分布的一维耦合","把同一编号保留到最后一次求和")
现在直接估计原信道 $P$ 的费用。设坐标 $Z_j=a_(J j)+sigma_j xi_j$，其中 $a_i=r X_i$，$sigma_j=sqrt(theta r_j)$。按任选顺序逐维观测。在给定全部历史 $z$ 后，当前坐标的分布函数为
$ F_z(x)=sum_i w_i(z) Phi((x-a_(i j))/sigma_j), quad
w_i(z) prop 1/m product_(k " 已观测") phi_(sigma_k)(z_k-a_(i k)). $
$phi_s$ 是标准差 $s$ 的中心正态密度，$phi=phi_1$，$Phi$ 是标准正态分布函数。后验权重和为 1。将当前坐标映到 $sqrt(q_j) Phi^(-1)(F_z(Z_j))$。条件目标律与历史无关，故所有目标坐标联合独立。整个过程从均匀编号出发，保留了原边缘。
#sub[平方费用只需要一个交叉矩]
令 $I(v)=phi(Phi^(-1)(v))$，端点连续取零。用 $I'(v)=-Phi^(-1)(v)$ 分部积分，有限高斯混合的尾项消失，得到
$ C(F)=integral_(-infinity)^infinity I(F(x))dif x=E [Z_j Phi^(-1)(F(Z_j))] $
右端对给定历史的条件律求期望。公式中的积分区域为整条实线。逐坐标费用为
$ q_j+sigma_j^2+av_i a_(i j)^2-2sqrt(q_j) E_z C(F_z). $
由于 $I''=-1/I$，$C$ 对混合是凹函数。单个条件分量有 $C=sigma_j$。因此只要把历史密度分解为若干正项，就能分别计算各项的交叉矩下界，剩余部分至少贡献对应质量乘 $sigma_j$。
#sub[可用有限网格替代连续历史]
对某个先前坐标取 $0<f<1$，$b=sigma sqrt(f(1-f))$。均匀格点 $v$ 的步长为 $h$，令 $eta=exp(-2pi^2 b^2/h^2)$，$c=(1-eta)/(1+eta)$。对任意有限格点子集都有
#boxx[$ c h sum_v phi_(sigma sqrt(1-f))(v-a) phi_(sigma sqrt(f))(z-v)<=phi_sigma(z-a). $]
证明时将左侧两个密度之积除以右侧密度。配方后得到一个关于 $v$、标准差为 $b$ 的高斯密度。它的周期求和乘以 $h$ 后，常数项为 1，其余 Fourier 系数绝对值之和为 $2 sum_(k>=1) eta^(k^2)<=2eta/(1-eta)$。再乘 $c$ 并删去非负项即得。
#pagebreak()
#title("07","有限求和　/　先证明误差方向，再使用浮点数","怎样把网格变成可复算的上界")
在已观测坐标上将第 6 页的正项逐坐标相乘。对格点组 $v$ 和真实标签 $i$，令
$ W_(v i)=1/m product_k c_k h_k phi_(sigma_k sqrt(1-f_k))(v_k-a_(i k)), quad m_v=sum_i W_(v i). $
格点给定后，余下的历史密度与编号无关，积分为 1。令 $F_v$ 的分量权重为 $W_(v i)/m_v$，省略零行。剩余质量可按真实标签分开。由凹性，
#boxx[$ E_z C(F_z)>=sigma_j+sum_v m_v (C(F_v)-sigma_j). $
历史为空时取单行 $1/m$。每个格点都保留原先的共同编号，提前把各维的后验权重分别平均会破坏这个分解。]
#sub[一维积分的误差扣除]
写 $F$ 为同方差混合，$p=F'$，$g=I compose F$，共同标准差为 $sigma$。由凹性 $p<=g/sigma$。对混合分量的得分做条件平均再用 Jensen，$integral (p'/p)^2 p<=1/sigma^2$。因此
$ integral |g''| <= integral p^2/g +integral |Phi^(-1)(F)| |p'|<= 2/sigma. $
第二项用了 Cauchy–Schwarz 和分位数变换。步长 $h'$ 的复合梯形和记作 $T$。每段线性插值积分误差核的最大绝对值为 $(h')^2/8$，区间外被积函数非负。故
$ C(F)>=max(sigma,T-(h')^2/(4sigma)). $
此处可舍弃两端尾部。所有不等式方向均针对精确算术，程序采用双精度，不提供区间认证。
#sub[主扫描和另一次独立选序]
主扫描只对前三维计算网格下界，余维直接使用相同条件噪声，把该维费用上估为 $av_i a_(i j)^2+(sigma_j-sqrt(q_j))^2$。后面的噪声独立于前三维和编号，目标的独立性得到保留。首轮顺序为 3、2、1。每组取费用上界最大的 70 个窗口改用 2、3、1，再取更新后的前 15 个加密为 3、2、1。每轮都和先前有效上界取小。
 
另选 26 组输入遍历六种顺序，余维同时考虑 XV 的前缀熵余项并取小。网格 122 和 124 的这组结果最大差约 $4.93 times 10^(-7)$。它们不参与第 8 页主表的取小。
#pagebreak()
#title("08","固定曲面　/　最高频段 7432 组输入","原始和截除版本均有改善")
沿用 XIII–XV 的亏格三离散曲面 $B(0.08)$ 和固定实基。取 $2048<=n$、$n+floor(n^alpha)<=4096$。按两种指数和两种输入分别取最大值。表中上下界统一除以 $B$，各列极值未必出现在同一窗口。改善数统计新上界严格小于 XV 的窗口数。
#tbl((1.55fr,1fr,1fr,1fr,1.05fr,1.58fr),[指数与输入],[XIV 下界],[XV 上界],[XVI 上界],[最坏起点],[改善数],
[.5　截除],[.860],[1.268],[.963],[3037],[1986 / 1986],
[.7　截除],[.234],[.853],[.599],[2341],[1681 / 1730],
[.5　原始],[.818],[2.928],[1.531],[3011],[1986 / 1986],
[.7　原始],[.140],[1.610],[.811],[3000],[1730 / 1730])
#image("high.svg",width:100%)
#text(size:9.6pt,fill:ash)[两图均为截除版本。横轴为起点，纵轴为归一化上下界，刻度不同。圆点标出 XVI 最大上界。各窗相互重叠。]
#sub[两处容易误读的数字]
$alpha=.5$ 的 3037 号截除窗原有 55 个编号，其中 44 个超径置零。其下界与新上界约为 .859677 和 .963192。改进主要缩小了可行区间，已有的下界仍大。
 
$alpha=.7$ 的 2343 号截除窗上界从 .853106 降到 .597455。此时最大上界移至 2341 号，为 .599014。直接跟踪旧极值窗口会低估本轮的最坏上界。
#boxx(warn:true)[小于 1 只是一条有限段数值记录。尚未证明归一化上界趋零。已有的离散谱和模型尾部也没有包含连续几何误差。]
#pagebreak()
#title("09","算术张量几何与算术张量曲线","共同编号是可以精确定位的结构")
#sub[一条真正的张量限制关系]
令 $e_i$ 暂表示标签空间的标准基。第 7 页每个历史维度有一个非负矩阵 $A_k$，其第 $i$ 列是该标签的格点权重。令 $F$ 的第 $i$ 列为当前坐标在积分节点上的分布函数值。则所有格点的未归一化分布函数组成的张量恰好是
$ (A_1 ⊗ ... ⊗ A_b ⊗ F) (1/m sum_i e_i^(⊗ (b+1))). $
这给出共同编号复制张量的一次局部线性映射。把 $F$ 换成全 1 行就得到每格质量。若把共同编号拆成多个独立编号，右侧会变成各个边缘平均的外积。第 5 页的构造说明这种分离可以丢掉主阶差异。
 
对上式任意矩阵展平，其秩至多 $m$。给出更大的秩即可排除用 $m$ 个共同标签精确表示该表。独立拼接这种矩阵时，对数秩相加。这里用到了张量限制的基本结构。归一化和凹函数积分是额外的非线性步骤，秩本身控制不了运输误差。
#sub[算术张量曲线的类比止于哪里]
OpenAI 的曲线系列从数域和带标记的对象出发构造高度配对与时间流。本稿使用的标记仅是实数能量档。举例来说，$H(x)=sum (1-r_k)x_k^2$ 极化后得到正定配对 $sum (1-r_k)x_k y_k$，这使第 4 页能按各方向的代价分配次数。但这里尚无从一般双曲曲面的三重积到数域对象、同时保持配对和谱尺度的映射。因此没有调用该系列的算术定理。
#boxx[*仍需证明的谱命题*　固定精度参数 $u$，对能量分档后的联合矩施加第 2 页的正核。需在原题所要求的曲面与基下，控制所得分布到高斯的距离，最后令 $u$ 上升。现有的分档与核构造只控制替换误差。]
#sub[来源与复算]
#set text(size:9.6pt,fill:ash)
#link("https://github.com/HyperbolicExplorer/Quantum-Classical-Optimal-Matching")[原题与量词]　·　研究稿 XII–XV 的信道和离散谱数据。124、122 是拼接谱文件的代号。前 600 项后接模型谱至 60000 项。本文的推导未经同行评审，不主张首创性。

#link("https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026")[OpenAI，Arithmetic tensor geometry]　·　#link("https://github.com/openai/math/tree/main/preprints/The-arithmetic-tensor-curve-December-30-2026/guide")[The arithmetic tensor curve，系列导读]　·　#link("https://dlmf.nist.gov/18.9")[NIST DLMF §18.9，正交多项式递推]　·　#link("https://arxiv.org/abs/2408.12385")[Musco 等，Chebyshev 矩匹配的相关工作]。后者讨论的距离和设定与本稿有别。
