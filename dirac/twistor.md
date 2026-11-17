光線を点とみなす空間（ツイスター空間）を時空ベクトルのエルミート行列表示から導入し、時空の点との対応、共形群の作用、波動方程式の解の積分表示を概説します。

# 概要

時空の記述は、ふつう点（事象）を基本とします。場は点の関数であり、光線は点の集まりです。ペンローズ（R. Penrose）が1967年に導入した**ツイスター理論**は、この関係を逆にします。光線を基本的な対象として1つの点で表し、時空の点は「そこを通る光線の集まり」として導かれる側に回します。[[penrose-twistor]]

本記事では、この入れ替えがどのような対応で、何が得られるのかを概説します。入口は時空スピノルの記事にあります。時空のベクトル$x$をエルミート行列$\hat X$で表すと$\det\hat X=x^2$となり、ローレンツ変換は$\hat X\mapsto\hat R\hat X\hat R^\dagger$と書けました。光的なベクトルは行列式が$0$の行列であり、それは1本の列ベクトル（スピノル）で書けます。ディラック方程式の記事では、$\psi\tilde\psi=0$となるワイルスピノルを密度・角・回転子への分解の対象外としましたが、本記事ではそのようなスピノルが主役になります。[[7shi-dirac2]][[7shi-dirac3]]

前提とするのは、次の事柄です。

- **エルミート行列表示**：$\hat X=x_0I+\sum_kx_k\hat\sigma_k$、$\det\hat X=x^2$、回転子$R$の作用は$\hat R\hat X\hat R^\dagger$（$\hat R\in\operatorname{SL}(2,\mathbb C)$）
- **反転と行列**：偶部分代数の元の反転は余因子行列に、$\gamma_0$で挟んだ反転はエルミート共役に対応する
- **ホップ写像**：$\mathbb C^2$の単位ベクトルから球面$S^2$への写像で、位相だけが異なるベクトルは同じ点に写る
- **ヘステネス形式**：ディラックスピノルは偶部分代数の元$\psi$で、虚数単位は右からの$\omega\sigma_3$、ワイルスピノルは右からの射影$P_\pm=(1\pm\sigma_3)/2$で得られる（「ディラックスピノルとしてのツイスター」の節で使う）

記号は時空スピノルの記事に合わせ、符号数は$(+,-,-,-)$、$x_0=ct$とします。行列にはハットを付けます。列ベクトルは$\xi,\eta\in\mathbb C^2$のようにギリシャ文字で書き、成分ごとの複素共役を$\eta^*$、エルミート共役（共役転置）を$\eta^\dagger$と書きます。

進め方は次のとおりです。まず、光的なベクトルがスピノルの2次式として書けることを確かめます。次に、光線を決めるのに足りない位置の情報をスピノルに付け加え、2つのスピノルの組としてツイスターを導入します。そのうえで、時空の点がツイスターの空間の中の直線になること、並進を含む変換が線形に作用して共形群が現れること、ツイスターがディラックスピノルと同じ空間の元であることを順に見ます。最後に、ツイスターの関数の周回積分が波動方程式の解を与えること（ペンローズ変換）を、最も簡単な場合について確かめます。

全体像の提示を目的とし、証明は$2\times2$行列の計算で済む範囲に限ります。変換が共形群全体を生成すること、無限遠を含めた時空の扱い、ヘリシティを持つ場への拡張は主張に留めます。曲がった時空やゲージ場への拡張、散乱振幅への応用は扱いません。番号付きの本編からは独立した記事です。

# 光的ベクトルとスピノル

## 階数1のエルミート行列

時空のベクトル$x=\sum_\mu x_\mu\gamma_\mu$は、パラベクトル$x\gamma_0=x_0+\boldsymbol x$の行列表示

$$
\hat X=x_0I+\sum_kx_k\hat\sigma_k=\begin{pmatrix}x_0+x_3&x_1-ix_2\\x_1+ix_2&x_0-x_3\end{pmatrix}
$$

で表されました。$\det\hat X=x^2$なので、光的なベクトル（$x^2=0$）は行列式が$0$のエルミート行列にあたります。$2\times2$行列の行列式が$0$であることは、階数が1以下であることを意味します。階数1のエルミート行列は、1本の列ベクトルから作れます。[[7shi-dirac2]]

&&&prop 光的ベクトルとスピノル [prop-null]
1. $\eta\in\mathbb C^2$、$\eta\ne0$とする。$\hat K=\eta\eta^\dagger$は未来向きの光的ベクトル$k$を表し、その成分は$k_0=\frac12\eta^\dagger\eta$、$k_j=\frac12\eta^\dagger\hat\sigma_j\eta$（$j=1,2,3$）である。
2. 未来向きの光的ベクトルはすべてこの形に書け、$\eta$は絶対値$1$の複素数倍を除いて一意である。
&&&

&&&prf
1：$(\eta\eta^\dagger)^\dagger=\eta\eta^\dagger$よりエルミートで、階数1だから行列式は$0$である。$\operatorname{tr}\hat K=\eta^\dagger\eta>0$で、$\operatorname{tr}\hat K=2k_0$だから未来向きである。成分は$k_0=\frac12\operatorname{tr}\hat K$、$k_j=\frac12\operatorname{tr}(\hat K\hat\sigma_j)$から得られる。

2：未来向きの光的ベクトルの行列$\hat K$はエルミートで、$\det\hat K=0$、$\operatorname{tr}\hat K>0$だから、固有値は$0$と$\operatorname{tr}\hat K$である。固有値$\operatorname{tr}\hat K$の単位固有ベクトルを$u$とすると$\hat K=(\operatorname{tr}\hat K)\,uu^\dagger$で、$\eta=\sqrt{\operatorname{tr}\hat K}\,u$と置けばよい。$\eta\eta^\dagger=\eta'\eta'^\dagger$なら、像を比べて$\eta'=\lambda\eta$であり、$|\lambda|^2=1$となる。
&&&

光的ベクトルは、スピノル$\eta$の2次式です。スピノルを$\eta\mapsto\hat R\eta$と変換すると$\hat K\mapsto\hat R\hat K\hat R^\dagger$となり、$k$はローレンツ変換を受けます。スピノルは片側から、ベクトルは両側から変換を受けるという関係が、ここでは$\hat K=\eta\eta^\dagger$という式に現れています。$\eta$に絶対値$1$の複素数（位相）を掛けても$k$は変わりません。

空間成分を$k_0$で割った$(k_1,k_2,k_3)/k_0$は単位ベクトルで、$\eta/|\eta|$のホップ写像の像です。また、$\hat K/2k_0$は純粋状態の密度行列と同じ形をしています。未来向きの時間的なベクトルは$\det\hat X>0$、$x_0>0$で、$\hat X/2x_0$は混合状態の密度行列（ブロッホ球の内部）にあたります。光円錐と、その内側の時間的なベクトルの関係は、ブロッホ球の表面と内部の関係と同じです。[[7shi-h]][[7shi-bloch]]

&&&rem ワイルスピノルの流れ
ヘステネス形式では、ディラックスピノル$\psi$（偶部分代数の元）の右から$P_+=(1+\sigma_3)/2$を掛けると、行列$\hat\psi$の第1列だけが残ります。この第1列を$\eta$とすると、ワイルスピノル$\psi P_+$の流れ$J=(\psi P_+)\gamma_0\widetilde{(\psi P_+)}$は、$J\gamma_0$が$\eta\eta^\dagger$に対応する光的ベクトルです。$\psi\tilde\psi=0$のスピノルは枠$e_\mu$を持ちませんが、$\psi P_+\ne0$なら光的な流れを1本持ちます。[[7shi-dirac3]]
&&&

## 天球

光的ベクトルの向きだけを考えるなら、$\eta$の$0$でない複素数倍はすべて同じ向きを与えます（$\eta$を正の実数倍すると$k$も正の実数倍され、位相は$k$を変えません）。したがって、向きは成分の比で決まります。

$$
\zeta=\frac{\eta_2}{\eta_1}\in\mathbb C\cup\{\infty\}
$$

時空の1点を通る光線の向きの全体は球面をなします。観測者にとっては、空のどの方向から光が届くかを表す球面で、これを**天球**と呼びます。比$\zeta$は、天球の点を立体射影で表した座標です。同次座標による球面の記述と同じ構造です。[[7shi-homog]]

$\hat R=\begin{pmatrix}a&b\\c&d\end{pmatrix}$によるローレンツ変換$\eta\mapsto\hat R\eta$は、比の上では

$$
\zeta\mapsto\frac{c+d\zeta}{a+b\zeta}
$$

という1次分数変換（メビウス変換）になります。ローレンツ変換は、天球には等角な変換として作用します。運動する観測者が見る星の配置は、静止した観測者が見る配置をメビウス変換で写したものです。$\hat R$と$-\hat R$は同じメビウス変換を与え、これは二重被覆の2対1に対応します。

# 光線とツイスター

## 光線に沿って変わらない量

光線は、点$x$を通り光的ベクトル$k$の向きに伸びる直線$\{x+sk\mid s\in\mathbb R\}$です。向きはスピノル$\eta$で表せますが、それだけでは光線は決まりません。同じ向きの光線は平行移動した分だけあり、どこを通るかの情報が要ります。

3次元空間の直線にも同じ事情があります。直線は向き$\boldsymbol d$だけでは決まらず、直線上の1点$\boldsymbol x$を使ったモーメント$\boldsymbol x\times\boldsymbol d$を添えると決まります。$\boldsymbol x$を直線上のどの点に取り替えても、$\boldsymbol d\times\boldsymbol d=0$によってモーメントは変わりません。

光線についても、光線上の点の取り方によらない量を$x$と$\eta$から作ります。$\eta$について線形な量を求めるなら、$x$の行列を$\eta$に掛けるのが自然です。光線上で$x$を$x+sk$に取り替えたときに値が変わらないためには、$k$の行列が$\eta$を消す必要があります。$\hat K\eta=\eta(\eta^\dagger\eta)$は$0$になりませんが、余因子行列を使うと消えます。

&&&def 余因子行列による表示
ベクトル$x$に対して、$\hat X$の余因子行列を$\check X$と書く。

$$
\check X=\operatorname{adj}\hat X=x_0I-\sum_kx_k\hat\sigma_k=\begin{pmatrix}x_0-x_3&-(x_1-ix_2)\\-(x_1+ix_2)&x_0+x_3\end{pmatrix}
$$
&&&

$\check X$もエルミート行列で、$\det\check X=x^2$です。偶部分代数の反転が余因子行列に対応したので、$\check X$は$x\gamma_0$の反転$\gamma_0x$の行列表示にあたります。[[7shi-dirac2]]

&&&lem
$\hat K=\eta\eta^\dagger$のとき、$\check K\eta=0$である。
&&&

&&&prf
$2\times2$行列では$\operatorname{adj}M=(\operatorname{tr}M)I-M$である。$\operatorname{tr}\hat K=\eta^\dagger\eta$より

$$
\check K\eta=(\eta^\dagger\eta)\eta-\eta(\eta^\dagger\eta)=0
$$

となる。
&&&

したがって$\check X\eta$は、光線上の点$x$の取り方によりません。向き$\eta$にこの量を添えた組が、光線を表す候補になります。

&&&def ツイスター
2つの列ベクトルの組$Z=(\xi,\eta)\in\mathbb C^2\oplus\mathbb C^2$を**ツイスター**と呼び、その全体$\mathbb T=\mathbb C^4$を**ツイスター空間**と呼ぶ。時空の点$x$とツイスター$Z$が

$$
\xi=i\,\check X\eta
$$

を満たすとき、$x$は$Z$に乗るという。この関係を**接続関係**と呼ぶ。
&&&

係数の$i$は慣習によるもので、次に見る条件がエルミート形式で書けるように付けてあります。光線$\{x+sk\}$（$\hat K=\eta\eta^\dagger$）の上の点は、すべて同じツイスター$(i\check X\eta,\eta)$に乗ります。

ローレンツ変換での振る舞いを確かめます。$\hat X\mapsto\hat R\hat X\hat R^\dagger$のとき、余因子行列は積の順序を逆にし、$\det\hat R=1$なら$\operatorname{adj}\hat R=\hat R^{-1}$なので、$\check X\mapsto(\hat R^\dagger)^{-1}\check X\hat R^{-1}$です。したがって、接続関係を保つ変換は次のようになります。

$$
\eta\mapsto\hat R\eta,\qquad\xi\mapsto(\hat R^\dagger)^{-1}\xi
$$

$\xi$と$\eta$は、$\operatorname{SL}(2,\mathbb C)$の異なる変換を受ける2種類のスピノルです。$\eta^\dagger\xi$はこの変換で変わりません。

&&&rem 文献の記号
文献ではツイスターを$Z^\alpha=(\omega^A,\pi_{A'})$、接続関係を$\omega^A=ix^{AA'}\pi_{A'}$と書きます。添字の上下とプライムの有無が、2種類のスピノルの変換則を区別しています。本記事の$(\xi,\eta)$は$(\omega^A,\pi_{A'})$にあたり、$x^{AA'}$は$\check X$に、文献の$\operatorname{SL}(2,\mathbb C)$の元は$(\hat R^\dagger)^{-1}$にあたります。$\omega$を擬スカラーに使っているため、記号は$(\xi,\eta)$としました。$\check X$は空間成分の符号を反転したベクトルの行列なので、α平面とβ平面の呼び分けやヘリシティの符号は、文献の向きの規約によっては逆になります。行列の成分の並べ方や係数も文献によって異なります。
&&&

## 実の点が乗る条件

ツイスター空間は複素4次元（実8次元）ですが、光線の全体はそれほど大きくありません。どのツイスターに時空の点が乗るのかを調べます。

&&&thm ツイスターと光線 [thm-ray]
$Z=(\xi,\eta)$、$\eta\ne0$とする。

1. $Z$に乗る時空の点が存在するための必要十分条件は、$\xi^\dagger\eta+\eta^\dagger\xi=0$である。
2. このとき、$Z$に乗る点の全体は、$\hat K=\eta\eta^\dagger$の表す$k$を向きとする1本の光線である。
&&&

&&&prf
1：$\xi=i\check X\eta$なら、$\check X$がエルミートなので$\eta^\dagger\check X\eta$は実数で、$\eta^\dagger\xi=i\,\eta^\dagger\check X\eta$は純虚数である。したがって$\eta^\dagger\xi+(\eta^\dagger\xi)^*=0$となる。逆に$\eta^\dagger\xi$が純虚数であるとし、$\alpha=-i\xi$と置く。$\eta^\dagger\alpha$は実数である。

$$
\check X_{(0)}=\frac{\alpha\eta^\dagger+\eta\alpha^\dagger}{\eta^\dagger\eta}-\frac{\eta^\dagger\alpha}{(\eta^\dagger\eta)^2}\,\eta\eta^\dagger
$$

はエルミートで、$\alpha^\dagger\eta=\eta^\dagger\alpha$に注意すると$\check X_{(0)}\eta=\alpha$となる。すなわち$\xi=i\check X_{(0)}\eta$である。

2：解の差$\check Y$は、$\check Y\eta=0$を満たすエルミート行列である。$\eta$に直交するベクトル$\eta_\perp=(-\eta_2^*,\eta_1^*)^T$を使うと、そのような行列は$\check Y=s\,\eta_\perp\eta_\perp^\dagger$（$s$は実数）に限られる。$\eta_\perp\eta_\perp^\dagger=(\eta^\dagger\eta)I-\eta\eta^\dagger=\operatorname{adj}(\eta\eta^\dagger)$だから、余因子行列を取り直すと$\hat Y=s\,\eta\eta^\dagger$である。したがって解の全体は$\{x_{(0)}+sk\}$である。
&&&

条件に現れた量は、ツイスター空間のエルミート形式です。

&&&def エルミート形式とヌルツイスター
$Z=(\xi,\eta)$、$W=(\xi',\eta')$に対して

$$
\langle Z,W\rangle=\xi^\dagger\eta'+\eta^\dagger\xi'
$$

と定める。$\langle Z,Z\rangle=0$となるツイスターを**ヌルツイスター**と呼ぶ。
&&&

$\langle Z,Z\rangle=\frac12\bigl(|\xi+\eta|^2-|\xi-\eta|^2\bigr)$と書けるので、この形式は正定値ではなく、符号数は$(2,2)$です。

$Z$を$0$でない複素数$\lambda$倍しても、接続関係$\lambda\xi=i\check X(\lambda\eta)$は同じ点の集まりを定めます。そこで、定数倍を同一視した空間を考えます。

&&&def 射影ツイスター空間
$\mathbb T$の$0$でない元を、$0$でない複素数倍について同一視した空間$\mathbb{PT}=\mathbb{CP}^3$を**射影ツイスター空間**と呼ぶ。ヌルツイスターの定める部分を$\mathbb{PN}$と書く。
&&&

$\mathbb{CP}^3$は実6次元で、$\mathbb{PN}$はそこに実数の条件を1つ課したものなので実5次元です。一方、光線は、時刻一定の空間の点（3次元）とそこでの向き（2次元）で決まるので、全体は5次元です。[ツイスターと光線](#thm-ray)は、この2つが対応することを述べています。

$$
\text{時空の光線}\quad\longleftrightarrow\quad\mathbb{PN}\text{の点（}\eta\ne0\text{）}
$$

$\eta=0$の点は、時空に無限遠を付け加えたときの光線にあたります。本記事では無限遠の扱いには立ち入りません。

# 点と光線の入れ替え

光線が$\mathbb{PN}$の1点になったので、今度は時空の点が何になるかを見ます。点$x$を固定すると、$x$が乗るツイスターは$(i\check X\eta,\eta)$の形のもので、$\eta$を動かすと$\mathbb T$の複素2次元の部分空間をなします。射影ツイスター空間では、これは複素射影直線です。

$$
L_x=\{(i\check X\eta,\eta)\mid\eta\ne0\}\big/\!\sim\ \cong\mathbb{CP}^1
$$

$L_x$の点は$\eta$の比で決まり、それは$x$を通る光線の向きでした。$L_x$は点$x$の天球そのものです。$x$が時空の（実の）点なら、$L_x$は$\mathbb{PN}$に含まれます。

時空の点は、それを通る光線の集まりとして、ツイスターの側の1本の直線になります。2点の関係は、2直線の関係に翻訳されます。

&&&prop 光的に離れた2点 [prop-meet]
$x\ne y$のとき、$L_x$と$L_y$が交わるための必要十分条件は、$(x-y)^2=0$である。
&&&

&&&prf
共有点があることは、$i\check X\eta=i\check Y\eta$となる$\eta\ne0$があること、すなわち$\det(\check X-\check Y)=0$と同値である。$\det(\check X-\check Y)=(x-y)^2$である。
&&&

2点が光的に離れていることは、2点を結ぶ光線があることです。その光線が、2直線の交点にあたります。対応をまとめると、次のようになります。

| 時空 | 射影ツイスター空間 |
|:---|:---|
| 光線 | $\mathbb{PN}$の点 |
| 点$x$ | $\mathbb{PN}$に含まれる直線$L_x$（$x$の天球） |
| 点$x$が光線の上にある | 点が直線$L_x$の上にある |
| 2点が光的に離れている | 2直線が交わる |
| 点$x$の光円錐 | $L_x$と交わる直線の全体 |

時空の側で2次式$(x-y)^2=0$で書かれた関係が、ツイスターの側では直線が交わるという接続の関係になっています。ただし、この対応に写っているのは光円錐の配置だけで、間隔$(x-y)^2$の値そのものは写っていません。

# 共形群

## 並進・ローレンツ変換・拡大

幾何代数の挟み込みは原点を動かせないので、並進を扱うには次元を増やす必要がありました。ツイスター空間では、並進が線形変換になります。$x$を$x+a$に移すと、$x$が乗っていたツイスター$(\xi,\eta)$は$(\xi+i\check A\eta,\eta)$に移ります。$\mathbb T=\mathbb C^4$の上の変換として、$2\times2$のブロックに分けた行列で書きます。[[7shi-pga]]

&&&fml 並進・ローレンツ変換・拡大
$$
T_a=\begin{pmatrix}I&i\check A\\0&I\end{pmatrix},\qquad
\Lambda_R=\begin{pmatrix}(\hat R^\dagger)^{-1}&0\\0&\hat R\end{pmatrix},\qquad
D_\lambda=\begin{pmatrix}e^{\lambda/2}I&0\\0&e^{-\lambda/2}I\end{pmatrix}
$$
&&&

$D_\lambda$は拡大$x\mapsto e^\lambda x$に対応します。$\xi=i\check X\eta$なら$e^{\lambda/2}\xi=i(e^\lambda\check X)(e^{-\lambda/2}\eta)$となるからです。3つとも、エルミート形式$\langle Z,W\rangle$を変えません。並進については、$\check A$がエルミートなので

$$
\langle T_aZ,T_aZ\rangle=\langle Z,Z\rangle+\eta^\dagger(i\check A)\eta+(i\check A\eta)^\dagger\eta=\langle Z,Z\rangle
$$

となります。

並進の行列は$T_a=I+N_a$、$N_a=\begin{pmatrix}0&i\check A\\0&0\end{pmatrix}$と書け、$N_a^2=0$なので$T_a=\exp N_a$です。射影幾何代数と共形幾何代数では、並進が平方$0$の2ベクトルの指数関数として現れ、1次で厳密に閉じました。ここでも同じ構造が、平方$0$の行列として現れています。[[7shi-pga]]

## 特殊共形変換

$T_a$は右上のブロックだけを持つ行列でした。左下のブロックだけを持つ行列も、エルミート行列$\hat B$を使えばエルミート形式を保ちます。

$$
C_b=\begin{pmatrix}I&0\\i\hat B&I\end{pmatrix}
$$

$C_b$は$\eta$を$\eta+i\hat B\xi$に移します。点$x$に乗るツイスター$(i\check X\eta,\eta)$は$(i\check X\eta,(I-\hat B\check X)\eta)$に移るので、$\eta'=(I-\hat B\check X)\eta$と置くと$\xi=i\check X(I-\hat B\check X)^{-1}\eta'$です。移った先の点$x'$は

$$
\check X'=\check X(I-\hat B\check X)^{-1}
$$

で与えられます。$x^2\ne0$、$x'^2\ne0$の範囲では、両辺の逆行列を取って

$$
\check X'^{-1}=\check X^{-1}-\hat B
$$

となります。$\check X^{-1}=\hat X/x^2$は反転$x\mapsto x/x^2$の行列なので、$C_b$は「反転し、$-b$だけ並進し、再び反転する」変換です。この変換を**特殊共形変換**と呼びます。$I-\hat B\check X$が可逆でない点は無限遠に移るので、すべての点で定義するには時空に無限遠を付け加える必要があります。

&&&def $\operatorname{SU}(2,2)$
$\mathbb T$の線形変換で、エルミート形式$\langle Z,W\rangle$を保ち、行列式が$1$のものの全体を$\operatorname{SU}(2,2)$と書く。
&&&

$\operatorname{SU}(2,2)$は実15次元の群です。上の4種類の変換の自由度は、並進4、ローレンツ変換6、拡大1、特殊共形変換4で、合わせて15です。これらが$\operatorname{SU}(2,2)$を生成すること、および光円錐の配置を保つ時空の変換（共形変換）がこの15次元で尽くされることは、本記事では証明しません。$\operatorname{SU}(2,2)$の元は直線を直線に、交わる直線を交わる直線に移すので、[光的に離れた2点](#prop-meet)より、時空の光円錐の配置を保ちます。ツイスター空間は、**共形群**が線形に作用する空間です。

スカラー行列$\pm I,\pm iI$は$\operatorname{SU}(2,2)$に属しますが、射影ツイスター空間の点を動かさず、時空には恒等変換として作用します。回転子の群がローレンツ群を二重に覆ったのと同じく、$\operatorname{SU}(2,2)$は共形群のうち恒等変換を含む連結成分を4対1で覆います（核は$\{\pm I,\pm iI\}$）。上の4種類の変換が生成するのも、この連結成分です。

&&&rem 共形幾何代数との関係
3次元空間の共形変換は、生成元を2つ（平方が$+1$と$-1$）加えた$\operatorname{Cl}_{4,1}(\mathbb R)$の回転子で表せました。同じ構成を時空代数$\operatorname{Cl}_{1,3}(\mathbb R)$に行うと$\operatorname{Cl}_{2,4}(\mathbb R)$になり、その2ベクトルは$\binom62=15$次元です。偶部分代数は$\operatorname{Cl}_{2,4}^0(\mathbb R)\cong\operatorname{Cl}_{4,1}(\mathbb R)\cong M_4(\mathbb C)$で、$\mathbb C^4$に作用します。ツイスターは、時空の共形幾何代数のスピノルにあたります。本記事ではこの構成には立ち入りません。[[7shi-pga]][[7shi-clif1]]
&&&

# ディラックスピノルとしてのツイスター

ローレンツ変換$\Lambda_R$は、$\xi$と$\eta$に別々の変換として作用しました。複素4成分で、ローレンツ変換が2成分ずつに分かれて作用するという構造は、ディラックスピノルをワイルスピノル2つに分けたときの構造と同じです。エルミート形式$\xi^\dagger\eta+\eta^\dagger\xi$は、行列形式で$\bar\Psi\Psi$と書かれる2次式にあたります。この対応を、ヘステネス形式で確かめます。[[7shi-dirac3]]

ディラックスピノル$\psi$は偶部分代数の元で、$2\times2$の複素行列$\hat\psi$に対応しました。その2つの列を$\hat\psi=(c_1,c_2)$と書きます。左からの回転子$R$はどちらの列も$\hat R$で変換するので、$\eta=c_1$と取れます。$\xi$は$(\hat R^\dagger)^{-1}$で変換する必要があるので、第2列をそのまま使うことはできません。

&&&prop ツイスターとディラックスピノル [prop-hestenes]
$\varepsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$とし、ディラックスピノル$\psi$（$\hat\psi=(c_1,c_2)$）にツイスター

$$
Z=(\xi,\eta),\qquad\xi=\varepsilon c_2^*,\qquad\eta=c_1
$$

を対応させる。この対応は実線形な全単射で、次が成り立つ。

1. 回転子$R$について、$R\psi$には$\Lambda_RZ$が対応する。
2. $\psi\,\omega\sigma_3$には$iZ$が対応する。
3. $\psi P_+$には$(0,\eta)$が、$\psi P_-$には$(\xi,0)$が対応する（$P_\pm=(1\pm\sigma_3)/2$）。
4. $\langle Z,Z\rangle=2\langle\psi\tilde\psi\rangle_0$である（$\langle\ \rangle_0$はスカラー部）。
5. ベクトル$a$について、$\psi-\omega\,a\,\psi P_+\gamma_0$には$T_aZ$が対応する。
&&&

&&&prf
$2\times2$行列$M$について$\varepsilon M^T\varepsilon^{-1}=\operatorname{adj}M$が成り立つ。$M$を$M^\dagger$に取り替えれば$\varepsilon M^*\varepsilon^{-1}=\operatorname{adj}(M^\dagger)$である。

1：$\hat R\hat\psi=(\hat Rc_1,\hat Rc_2)$であり、$\det\hat R=1$より$\varepsilon(\hat Rc_2)^*=\varepsilon\hat R^*\varepsilon^{-1}\,\varepsilon c_2^*=(\hat R^\dagger)^{-1}\xi$となる。

2：$\omega\sigma_3$の行列は$i\hat\sigma_3$なので、右から掛けると列は$(ic_1,-ic_2)$になり、$\varepsilon(-ic_2)^*=i\,\varepsilon c_2^*$である。

3：$\hat P_+=\operatorname{diag}(1,0)$、$\hat P_-=\operatorname{diag}(0,1)$は、それぞれ第1列、第2列だけを残す。

4：$\xi^\dagger\eta=c_2^T\varepsilon^Tc_1=c_{11}c_{22}-c_{12}c_{21}=\det\hat\psi$である。$\psi\tilde\psi$は$\det\hat\psi$に対応し（$\omega\leftrightarrow i$）、スカラー部は実部にあたるので、$\langle Z,Z\rangle=2\operatorname{Re}\det\hat\psi=2\langle\psi\tilde\psi\rangle_0$となる。

5：偶部分代数の元$Y$について、$\gamma_0\tilde Y\gamma_0$が$\hat Y^\dagger$に対応するので、$\gamma_0Y\gamma_0$は$(\operatorname{adj}\hat Y)^\dagger=\varepsilon\hat Y^*\varepsilon^{-1}$に対応する。$Y=\psi P_+$では$\hat Y=(c_1,0)$で、$\hat Y^*\varepsilon^{-1}=(0,-c_1^*)$である。$aY\gamma_0=(a\gamma_0)(\gamma_0Y\gamma_0)$の行列は$(0,-\hat A\varepsilon c_1^*)$となり、$-\omega\,aY\gamma_0$の行列は$(0,i\hat A\varepsilon c_1^*)$である。したがって第2列は$c_2+i\hat A\varepsilon c_1^*$になり、

$$
\varepsilon(c_2+i\hat A\varepsilon c_1^*)^*=\xi-i\,\varepsilon\hat A^*\varepsilon\,\eta=\xi+i\check A\eta
$$

となる。最後の等号では$\varepsilon\hat A^*\varepsilon=-\varepsilon\hat A^*\varepsilon^{-1}=-\operatorname{adj}(\hat A^\dagger)=-\check A$を使った。
&&&

ツイスター空間$\mathbb T$は、実8次元の空間としてディラックスピノルの空間（偶部分代数）と同じものです。対応の内容を読み取ります。

- **複素構造**：ツイスター空間の虚数単位$i$は、右からの$\omega\sigma_3$です。ディラック方程式の記事では、量子力学の虚数単位を右から掛かる2ベクトルとして読みました。ツイスター空間を複素4次元の空間とみなす複素構造も、同じ右乗算です。
- **2種類のスピノル**：$\eta$と$\xi$は、右からの射影$P_+$と$P_-$で分けたワイルスピノルです。
- **エルミート形式**：$\psi\tilde\psi\ne0$のとき、分解$\psi\tilde\psi=\rho e^{\omega\beta}$により$\langle Z,Z\rangle=2\rho\cos\beta$です。ヌルツイスターは、$\psi\tilde\psi$のスカラー部が消えるスピノル（$\beta=\pm\pi/2$のもの、および$\psi\tilde\psi=0$のもの）にあたります。$\gamma_0$と可換なパウリスピノルは$\beta=0$で、$\xi=\eta$のツイスターに対応します。[[7shi-dirac2]]
- **並進**：ローレンツ変換は左からの回転子として$\psi$全体に掛かりますが、並進は$P_+$の部分から作った量を$P_-$の部分に加えます。ディラック方程式の理論では、並進は場の引数$x$を動かすだけで、スピノルの値には作用しませんでした。ツイスターは、同じ空間の元に、並進まで含めた群が作用するようにしたものです。

# ヌルでないツイスター

## α平面

$\langle Z,Z\rangle\ne0$のツイスターには、時空の点は乗りません。しかし、$x$の成分を複素数に広げれば（$\check X$を任意の複素行列にすれば）、接続関係$\xi=i\check X\eta$は必ず解を持ちます。解の1つを$\check X_{(0)}$とすると、一般の解は

$$
\check X=\check X_{(0)}+v\,\eta_\perp^\dagger\qquad(v\in\mathbb C^2)
$$

です。$v\,\eta_\perp^\dagger$は階数1以下なので行列式が$0$で、この形の行列どうしの差もまた同じ形です。したがって解の全体は、どの2点も光的に離れている複素2次元の平面です。これを**α平面**と呼びます（α平面とβ平面の呼び分けは、注意「文献の記号」で述べたとおり規約によります）。$\eta\ne0$のツイスターは、複素化した時空のα平面と対応します。ヌルツイスターの場合は、そのα平面が実の点を含み、実の点の全体が光線になります。

方向の空間$\{v\,\eta_\perp^\dagger\}$は、複素4次元のベクトル空間の中で、2次形式$\det$が恒等的に$0$になる2次元の部分空間です。これは極大等方部分空間であり、スピノル$\eta$はそれに対応する純粋スピノルの例になっています。[[7shi-ladder]]

## ロビンソン合同

ヌルでないツイスター$Z$を、実の時空の中で見る方法もあります。$Z$そのものには光線が対応しないので、$\langle Z,W\rangle=0$となるヌルツイスター$W$の表す光線の集まりを考えます。

$Z$がヌルツイスターの場合、これは$Z$の光線と交わる光線の集まりです。$Z=(i\check X\eta,\eta)$、$W=(i\check Y\eta',\eta')$とすると$\langle Z,W\rangle=i\,\eta^\dagger(\check Y-\check X)\eta'$で、2本の光線が交わるなら、交点を$x=y$に取れるので$0$になります。ただし逆は有限の時空では成り立たず、平行な光線（無限遠で交わるとみなせるもの）も$\langle Z,W\rangle=0$を満たします。

$Z$がヌルでない場合を、具体例で計算します。

&&&prop ロビンソン合同の向き [prop-robinson]
$a\ne0$を実数とし、$Z_0=(\xi_0,\eta_0)$、$\xi_0=(0,a)^T$、$\eta_0=(0,1)^T$と置く（$\langle Z_0,Z_0\rangle=2a$）。時刻$x_0=0$の空間の各点$\boldsymbol x=(x_1,x_2,x_3)$について、その点を通り$\langle Z_0,W\rangle=0$を満たす光線$W$がただ1本あり、その空間的な向きは次の単位ベクトルである。

$$
\boldsymbol n(\boldsymbol x)=\frac1{a^2+|\boldsymbol x|^2}\begin{pmatrix}2(x_1x_3-ax_2)\\2(x_2x_3+ax_1)\\a^2-x_1^2-x_2^2+x_3^2\end{pmatrix}
$$
&&&

&&&prf
点$x$を通る向き$\eta$の光線は$W=(i\check X\eta,\eta)$で、$\check X$がエルミートなので

$$
\langle Z_0,W\rangle=\xi_0^\dagger\eta+i\,\eta_0^\dagger\check X\eta=(\xi_0-i\check X\eta_0)^\dagger\eta
$$

である。$x_0=0$では$v=\xi_0-i\check X\eta_0=(x_2+ix_1,\ a-ix_3)^T$で、$a\ne0$より$v\ne0$である。$v^\dagger\eta=0$となる$\eta$は定数倍を除いて$\eta=(-v_2^*,v_1^*)^T$だけで、光線は1本に決まる。この$\eta$について$\eta^\dagger\eta=a^2+|\boldsymbol x|^2$であり、[光的ベクトルとスピノル](#prop-null)の成分の式から$\boldsymbol n=(k_1,k_2,k_3)/k_0$を計算すると上の式になる。
&&&

空間の各点を1本ずつ光線が通り、空間を埋め尽くしています。このような光線の族を**ロビンソン合同**と呼びます。向きの式は、四元数で書くと見通しがよくなります。$q=a-x_1\mathbf i-x_2\mathbf j-x_3\mathbf k$と置くと

$$
\boldsymbol n(\boldsymbol x)\ \longleftrightarrow\ \frac{q\,\mathbf k\,q^*}{|q|^2}
$$

で、空間の点から作った四元数$q$で$\mathbf k$を回転したものです。単位四元数$u$に対する$u\mathbf ku^*$はホップ写像でした。ホップ写像の値を、空間の各点に向きとして並べたものになっています。[[7shi-h]]

この向きの場に沿って進む曲線（各点で$\boldsymbol n$に接する曲線）は、3次元球面$S^3$のホップファイバーを立体射影で空間に写したものに一致します。本記事ではこの証明には立ち入りません。写した先では、ファイバーは$x_3$軸と、$x_1x_2$平面の中の半径$|a|$の円と、それ以外の点を通る円になり、どの2つも互いに1回ずつ絡みます（$x_3$軸は無限遠を通る円とみなします）。これらの円は、時刻を固定したときの向きの場に接する曲線です。合同をなす光線そのものは時空の直線で、円をたどるわけではありません。図は、そのうちの$x_3$軸と半径$|a|$の円（赤）、および1つのトーラスの上に並ぶ8本の円（青）を描いたものです。

![ロビンソン合同の向きに接する曲線](images/twistor-robinson.svg)

光線の向きは、$x_3$軸を中心としてねじれながら空間を埋めています。ねじれの向きは$a$の符号、すなわち$\langle Z_0,Z_0\rangle$の符号で決まり、$a\to0$でねじれがなくなり、基準の光線から離れたところでは、1本の光線と交わるか平行な光線の集まりに戻ります。ツイスター（twistor）という名前は、このねじれ（twist）に由来します。時刻$x_0$での向きは、上の式の$x_3$を$x_3+x_0$に置き換えたもので、この模様は形を変えずに$x_3$軸の負の向きに光の速さで移動します。

物理的には、ツイスターは質量$0$の粒子の運動量と角運動量をまとめたものと解釈され、射影化する前のツイスターの$\langle Z,Z\rangle$は、適切に規格化するとそのヘリシティ（運動量の向きのスピンの成分）に比例します。ヌルツイスターはヘリシティ$0$の場合で、1本の光線に沿って進む粒子にあたります。この解釈には、本記事では立ち入りません。

# 正則関数から場へ

## 光的な座標の関数

光線の空間の上の関数は、時空の側では何になるのかを考えます。手がかりは2次元の調和関数です。複素数$z=x+iy$の正則関数$f(z)$は、ラプラス方程式$(\partial_x^2+\partial_y^2)f=0$を満たします。$z$が$x,y$の1次式で、その係数$(1,i)$の2乗の和が$1+i^2=0$となるからです。関数が、係数の2乗の和が$0$になる1次式だけを通して変数に依存していれば、2階の方程式は自動的に満たされます。[[7shi-cla1]]

時空でこの役を担うのが、接続関係の$\xi=i\check X\eta$です。$\eta$を固定すると、$\xi$の2つの成分$\xi_1,\xi_2$は$x_0,\dots,x_3$の複素係数の1次式です。

&&&lem
$\eta\in\mathbb C^2$について、次が成り立つ（${}^T$は転置で、複素共役は取らない）。

$$
\sum_{k=1}^3(\hat\sigma_k\eta)(\hat\sigma_k\eta)^T=\eta\eta^T
$$
&&&

&&&prf
$\hat\sigma_1\eta=(\eta_2,\eta_1)^T$、$\hat\sigma_2\eta=(-i\eta_2,i\eta_1)^T$、$\hat\sigma_3\eta=(\eta_1,-\eta_2)^T$である。左辺の$(1,1)$成分は$\eta_2^2-\eta_2^2+\eta_1^2$、$(1,2)$成分は$\eta_1\eta_2+\eta_1\eta_2-\eta_1\eta_2$、$(2,2)$成分は$\eta_1^2-\eta_1^2+\eta_2^2$で、右辺に一致する。
&&&

&&&prop 接続関係を通した関数 [prop-wave]
$f(\xi_1,\xi_2)$を2変数の正則関数とし、$\eta$を固定する。$F(x)=f(i\check X\eta)$は、定義される範囲で波動方程式$\square F=0$を満たす（$\square=\partial_0^2-\sum_k\partial_k^2$）。
&&&

&&&prf
$\partial_0\xi=i\eta$、$\partial_k\xi=-i\hat\sigma_k\eta$である。$f$の2階の偏導関数を$f_{AB}$と書くと、連鎖律より

$$
\square F=\sum_{A,B}f_{AB}\Bigl(\partial_0\xi_A\,\partial_0\xi_B-\sum_k\partial_k\xi_A\,\partial_k\xi_B\Bigr)=\sum_{A,B}f_{AB}\Bigl(-\eta_A\eta_B+\sum_k(\hat\sigma_k\eta)_A(\hat\sigma_k\eta)_B\Bigr)
$$

であり、補題より括弧の中は$0$である。
&&&

$\xi_1,\xi_2$は、2次元の$z=x+iy$にあたる「光的な複素座標」です。その関数は、どんな形であっても波動方程式の解になります。

## 周回積分

$\eta$を1つに固定した解は、特定の光線の向きに結び付いた特殊な解です。より広い解を得るには、$\eta$について重ね合わせます。点$x$を固定すると、$\eta$の比は直線$L_x$（$x$の天球）の点を表すので、重ね合わせは$L_x$の上の積分になります。

積分が$\eta$の比だけで決まるようにするには、被積分関数が$\eta$の定数倍で変わらないことが必要です。$\eta_1d\eta_2-\eta_2d\eta_1$は$\eta\mapsto\lambda\eta$で$\lambda^2$倍になるので、$f$には次数$-2$の同次性$f(\lambda Z)=\lambda^{-2}f(Z)$を課します。

&&&fml ツイスター関数の周回積分
$f(Z)=f(\xi,\eta)$を、$\mathbb T$の開集合で$0$でない複素数倍について閉じたものの上で定義された、次数$-2$の同次な正則関数とする。

$$
\varphi(x)=\frac1{2\pi i}\oint f(i\check X\eta,\eta)\,(\eta_1d\eta_2-\eta_2d\eta_1)
$$

は、波動方程式$\square\varphi=0$を満たす。積分は、$L_x$の上で$f$の特異点を避けて取った閉曲線に沿って行う。
&&&

$\eta$の比の空間で同じ閉曲線を取ると、極がこの閉曲線を横切らない$x$の近傍では、$x$での微分を積分の中に入れられます。したがって、[接続関係を通した関数](#prop-wave)から$\square\varphi=0$が従います。

&&&ex 最も簡単な例
$f(\xi,\eta)=\dfrac1{\xi_1\xi_2}$とする。$\eta=(1,\zeta)^T$と取ると$\eta_1d\eta_2-\eta_2d\eta_1=d\zeta$で、

$$
\xi_1=i\bigl((x_0-x_3)-(x_1-ix_2)\zeta\bigr),\qquad\xi_2=i\bigl(-(x_1+ix_2)+(x_0+x_3)\zeta\bigr)
$$

である。被積分関数は、$\zeta$の関数として2つの極

$$
\zeta_1=\frac{x_0-x_3}{x_1-ix_2},\qquad\zeta_2=\frac{x_1+ix_2}{x_0+x_3}
$$

を持つ。$\zeta_1$だけを反時計回りに囲む閉曲線で積分すると、留数の計算から

$$
\varphi(x)=\frac1{(x_0-x_3)(x_0+x_3)-(x_1-ix_2)(x_1+ix_2)}=\frac1{x^2}
$$

となる。$1/x^2$は、$x^2\ne0$の範囲で波動方程式を満たす。2つの極の差は$\zeta_1-\zeta_2=\dfrac{x^2}{(x_1-ix_2)(x_0+x_3)}$で、原点の光円錐$x^2=0$の上では2つの極が重なり、閉曲線を間に通せなくなる。解の特異性は、ここから生じている。
&&&

この積分表示では、時空の側の微分方程式が、ツイスターの側では関数が正則であることに吸収されています。$f$には、微分方程式にあたる条件は何も課していません。時空の点$x$での場の値は、$x$の天球$L_x$の上の周回積分として取り出されます。複素解析で、正則関数の値が周回積分で表されたことの類似です。[[7shi-cla3]]

$f$と$\varphi$の対応は1対1ではありません。例では、$\zeta_1$の近くで正則な関数を$f$に加えても$\varphi$は変わりません。この不定性まで含めて対応を正確に述べるには層係数コホモロジーが必要で、本記事では扱いません。また、同次性の次数を$-2$から変え、被積分関数に$\eta$の成分を掛ける（あるいは$\xi$で微分する）ことでスピノルの添字を持つ積分を作ると、ヘリシティを持つ質量$0$の場の方程式（質量$0$のディラック方程式$D\psi=0$や、真空のマクスウェル方程式$DF=0$）の解が得られます。次数$-2h-2$の関数がヘリシティ$h$の場に対応し、得られるのは一方のカイラル成分です。この対応を**ペンローズ変換**と呼びます。[[7shi-dirac3]][[7shi-em4]][[huggett-tod]]

# まとめ

本記事では、光線を点とみなすツイスター空間を、時空ベクトルのエルミート行列表示から導入しました。

- **光的ベクトルとスピノル**：未来向きの光的ベクトルは$\hat K=\eta\eta^\dagger$と書け、$\eta$の位相は落ちます。向きは成分の比$\zeta$で決まり、ローレンツ変換は天球にメビウス変換として作用します。
- **ツイスター**：余因子行列$\check X$について$\check K\eta=0$なので、$\xi=i\check X\eta$は光線に沿って変わりません。組$Z=(\xi,\eta)\in\mathbb C^4$がツイスターです。
- **光線との対応**：$\eta\ne0$のツイスターに時空の点が乗るのは$\langle Z,Z\rangle=0$の場合で、乗る点の全体は光線です。光線の全体は、射影ツイスター空間$\mathbb{CP}^3$の実5次元の部分$\mathbb{PN}$のうち、$\eta\ne0$の部分にあたります。
- **点と光線の入れ替え**：時空の点は$\mathbb{PN}$の中の直線（その点の天球）になり、2点が光的に離れていることは2直線が交わることに対応します。
- **共形群**：並進・ローレンツ変換・拡大・特殊共形変換が、エルミート形式を保つ線形変換として作用します。並進は平方$0$の行列の指数関数です。
- **ディラックスピノルとの対応**：ツイスター空間は偶部分代数と同じ空間で、虚数単位は右からの$\omega\sigma_3$、$\xi$と$\eta$は右からの射影で分けたワイルスピノル、エルミート形式は$2\langle\psi\tilde\psi\rangle_0$です。
- **ヌルでないツイスター**：複素化した時空ではα平面に対応します。実の時空では、ホップファイバーに沿ってねじれた光線の族（ロビンソン合同）として見えます。
- **ペンローズ変換**：$f(i\check X\eta,\eta)$は波動方程式を満たし、次数$-2$の同次な正則関数の周回積分が波動方程式の解を与えます。

&&& 光的ベクトル
$\eta\in\mathbb C^2$、$\eta\ne0$に対して、$\hat K=\eta\eta^\dagger$は未来向きの光的ベクトルを表す。
$$
k_0=\frac12\eta^\dagger\eta,\qquad k_j=\frac12\eta^\dagger\hat\sigma_j\eta
$$
&&&

&&& 接続関係
$\check X=x_0I-\sum_kx_k\hat\sigma_k$とする。
$$
\xi=i\,\check X\eta
$$
&&&

&&& エルミート形式
$\eta\ne0$のとき、実の点が乗る条件は$\langle Z,Z\rangle=0$である。
$$
\langle Z,W\rangle=\xi^\dagger\eta'+\eta^\dagger\xi'
$$
&&&

&&& 並進と特殊共形変換
$$
T_a=\begin{pmatrix}I&i\check A\\0&I\end{pmatrix},\qquad C_b=\begin{pmatrix}I&0\\i\hat B&I\end{pmatrix}
$$
&&&

&&& ディラックスピノルとの対応
$\hat\psi=(c_1,c_2)$に対して$\xi=\varepsilon c_2^*$、$\eta=c_1$とする。
$$
\langle Z,Z\rangle=2\langle\psi\tilde\psi\rangle_0,\qquad iZ\leftrightarrow\psi\,\omega\sigma_3,\qquad T_aZ\leftrightarrow\psi-\omega\,a\,\psi P_+\gamma_0
$$
&&&

&&& 周回積分
$f$は$\mathbb T$の開集合（$0$でない複素数倍で閉じたもの）の上の、次数$-2$の同次な正則関数とする。
$$
\varphi(x)=\frac1{2\pi i}\oint f(i\check X\eta,\eta)\,(\eta_1d\eta_2-\eta_2d\eta_1),\qquad\square\varphi=0
$$
&&&
