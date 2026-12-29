# del Pezzo 三様体の二超平面補集合の HMS

2026-12-29 / v0.121　研究中

[研究方針と再開点](00_research_plan.md) ・ [主原稿 v0.53](papers/del-pezzo-threefold-mirror.tex) ・ [研究ノート](01_research_notes.md) ・ [文献](papers/references.bib) ・ [検算](checks/README.md)

滑らかな複素射影三様体 $Z$ に豊富な Cartier 因子 $H$ があり、$-K_Z\sim 2H$ とする。$S,T\in\lvert H\rvert$ を互いに横断的な滑らかな二元とする。$S\cap T$ は楕円曲線で、$X=Z\setminus(S\cup T)$ はアフィンな対数 Calabi–Yau 三様体である。[elliptic-logcy-mirror](https://github.com/uedakazushi/elliptic-logcy/blob/42caae9194fcd123e7f8a6ccd4cbb5dc35594abd/papers/elliptic-logcy-mirror.tex) の例を、半反標準系の鉛筆から一様に扱う。

## ミラーと主張の範囲

**主稿定理 1.2 は全九型に対する証明案である。** 標準の完全シンプレクティック構造、対数体積形式による整数次数、背景類零、複素係数で

$$
\operatorname{Perf}\mathcal W(X)\simeq \operatorname{Perf}(\widetilde W_d),
\qquad W_d=\{(p,x,y)\in Y_d\times\mathbb A^2\mid xy=f_d(p)\}
$$

を提案する。左辺は有限のシフト、直和、錐と直和因子を加えた圏である。右辺の $Y_d$ は有理楕円曲面から無限遠の $I_d$ を除いたもの、$f_d$ はその楕円束の座標である。$Y_d\times\mathbb A^1_x$ の零切断の中で $f_d=0$ の各成分を重複度の回数だけ順に吹き、最後の零切断の狭義変換を除くと [クレパント解消](papers/sections/uniform.tex) $\widetilde W_d$ が得られる。

$d=H^3$ とし、表では稠密トーラス上の $\varphi=\varepsilon_d f_d$ を書く。主稿の符号は $d\le4$ で $\varepsilon_d=1$、$d\ge5$ で $\varepsilon_d=-1$ である。トーラス上の式だけで成分を数えると、基点の解消で現れる成分を落とし得る。各行の曲面は [低次数](papers/sections/tubular.tex)、[次数 4](papers/sections/uniform.tex)、[高次数](papers/sections/high.tex) の記述に従って取る。

| $d$ | 偏極三様体の型 | $f_d=0$ | $\varphi(s,t)$ | HMS の証明箇所 |
|---|---|---|---|---|
| 1 | 重み $(1,1,1,2,3)$ の六次 | $\mathrm{II}^*$ | $(1+s+t)^6/(st^2)$ | [定理 17.3](papers/sections/order.tex) |
| 2 | 重み $(1,1,1,1,2)$ の四次 | $\mathrm{III}^*$ | $(1+s+t)^4/(st)$ | [定理 17.3](papers/sections/order.tex) |
| 3 | 三次超曲面 | $\mathrm{IV}^*$ | $(1+s+t)^3/(st)$ | [定理 17.3](papers/sections/order.tex) |
| 4 | 二次式二本の完全交叉 | $I_1^*$ | $(1+s)^2(1+t)^2/(st)$ | [定理 12.4](papers/sections/degree-four.tex) |
| 5 | $\operatorname{Gr}(2,5)\cap\mathbb P^6$ | $I_5$ | $(1+s)(1+t)(1+s+t)/(st)$ | [定理 10.1](papers/sections/high.tex) |
| 6 | 旗多様体 $\operatorname{Fl}(1,2;3)$ | $I_3$ | $(1+s)(1+t)(1+st)/(st)$ | [定理 10.1](papers/sections/high.tex) |
| 6 | $(\mathbb P^1)^3$ | $I_2$ | $(1+s+st)(1+t+st)/(st)$ | [定理 10.1](papers/sections/high.tex) |
| 7 | $\mathbb P^3$ の一点の爆発 | $I_2$ | $(1+s+t)(1+st)/(st)$ | [定理 10.1](papers/sections/high.tex) |
| 8 | $(\mathbb P^3,\mathcal O(2))$ | $I_2$ | $s+t+s^{-1}+t^{-1}$ | [定理 10.1](papers/sections/high.tex) |

ここでの超平面は偏極の切断で、次数 1、2 を含む。指数を厳密に 2 とする場合は最後の行を除く。次数 6 の二行は同一の楕円曲面上で原点を変える。[次数 5 の例](papers/sections/high.tex) ではトーラス内の三成分が基点の解消後に五角形となる。特異な三様体や非横断的な境界は主張に含めない。和が被約単純正規交叉で一方が可約なら [可約切断稿](papers/reducible.tex) を参照。

圏同値の構成、両側を別々に計算して得る一致、有限範囲の検算を分けている。HMS は追加の標識仮定を置かない証明案まで進んだ。独立査読、形式検証、新規性の確定は未了である。

## 読み方

| 調べたいこと | 入口 |
|---|---|
| 基本の圏同値と二つの証明経路 | [主原稿](papers/del-pezzo-threefold-mirror.tex) の定理 1.2、[切断](papers/sections/pencil.tex)、[解消](papers/sections/uniform.tex) |
| 停止を残す切断、有限回転と帯の安定化を同時に選ぶ | [第 9.4 節](papers/sections/pencil.tex)、[補題 9.4〜命題 9.6](papers/sections/bandswap.tex)、[補題 15.2 と命題 15.3](papers/sections/hopf.tex)、[系 17.6](papers/sections/order.tex) |
| 消滅路の対、平面と最小生成系、解消ごとの点の判定、部分移送で戻るトーラス | [消滅路稿](papers/thimbles.tex) |
| 同値を仮定せずに九型を区別する | [定理 1.1 の証明](papers/sections/hochschild.tex)、[ミラーでの別計算](papers/sections/hodge.tex) |
| 固有対象からの復元と生成の段数、Viterbo 関手 | [反射性稿](papers/reflexivity.tex) |
| 一枚を戻す操作、分岐被覆、係数体 | [相対特異点圏](papers/sections/excision.tex)、[重複ファイバー稿](papers/multiple.tex) |
| 二軸と固有台の格子、円周作用から来る類 | [主稿第 30 節の Chern 指標の計算](papers/sections/chern.tex) |
| 低次数を保つ変形と二形式で重み付けした余芯の圏 | [変形稿](papers/deformations.tex) |
| BV 作用素、負巡回ホモロジー、dilation の次数と定数軌道 | [円周作用稿](papers/cyclic.tex) |
| 低次数のもう一つの計算と一般の指数列 | [Brieskorn–Pham 稿](papers/brieskorn.tex) |
| 直和因子、余芯、被覆の移送、三角生成の整数障害 | [代数的 K 理論稿](papers/k-theory.tex) |
| ラグランジュ部分多様体の存在、基本類、位相 | [閉完全ラグランジュ稿](papers/lagrangians.tex)、[素分解稿](papers/essential.tex) |
| 二つの超平面を動かす写像類、小周回の球面関手、枠付き組紐、同じポテンシャルの三トーラス | [鉛筆の作用稿](papers/pencil-actions.tex) |
| 切れ目の回転と自己同値 | [組紐稿](papers/braids.tex) |
| 接触境界、捻りの長さと充填 | [境界稿](papers/boundary.tex)、[境界捻り稿](papers/factorizations.tex) |
| 三次に固有の二経路 | [Koszul 双対性稿](papers/cubic-koszul.tex)、[停止解除稿](papers/cubic-stop.tex) |
| 可約な超平面切断 | [可約切断稿](papers/reducible.tex) |
| 手元での再現 | [組版手順](#再現)、[各スクリプトの検算範囲](checks/README.md) |

## 二切断の HMS の構成

- **圏同値の証明案**　$\operatorname{Perf}\mathcal W(X)\simeq\operatorname{Perf}(\widetilde W_d)$ を目標に、[次数 5〜8](papers/sections/high.tex) で節点の剛性、[次数 4](papers/sections/degree-four.tex) で二つの対合、[次数 1〜3](papers/sections/order.tex) で重み付き超曲面の有限群商を使う。圏の貼り合わせ、完全シンプレクティック構造と標識の独立検証、新規性確認を残す。
- **超平面束の切断**　[切断帯からの包含と挿入](papers/sections/pencil.tex) を同じ関手に移し、円環と円板を貼る。第 9.2 節では内外の消滅円板を芯と余芯に取り、外周の停止を保って生成を示す。第 9.4 節では残す停止の集合ごとに全ての壁の押し幅を変え、商と切断を同時に比較する。図 1 に基づいて例外列の順を指定する。[一臨界点の計算](papers/sections/transport.tex) では図 2 の清浄交叉と円板から来るスピンにより、消滅円を含めて挿入の右随伴を決定する。正の法円を先に置くと、[円板の Euler 形式](papers/sections/variation.tex) は巻数 $h$ の被覆で交線の交点形式の $-h$ 倍である。交線の一次格子は、ミラー楕円曲線の階数と次数の格子に行列式 $-1$ で移る。
- **帯の移送と球面性**　[三つの商と二つの随伴](papers/sections/bandswap.tex) では、三次の停止解除稿で用いた三つの商から区間反転を決める方法を全型で使う。二停止の圏で挿入の左右両随伴を作り、像による生成を仮定せず $R_J\to C_J L[1]$ が同型となることを示す。命題 9.6 では一周の作用を帯の上で計算し、頁の原始形式に完全項がある場合も扱う。[有限群と安定化](papers/sections/hopf.tex) の補題 15.2 の平均には群の位数の可逆性で足り、これを外すと二対象の例で失敗する。
- **中心からの復元**　[球面関手のモナド](papers/sections/cartier.tex) で現れる関数 $f$ について、[零切断で消える作用](papers/sections/linear.tex) を円板側に延長する。中心が一意分解整域なら $f$ は一次式となる。ここでは射の有限生成性は要らない。さらに [Hochschild コチェインの正方形](papers/sections/centre.tex) により、中心が正規かどうかにかかわらず中心全体が $zv=f(w)$ の関数環となることを示す。解消前の空間への制限は 0、1 次で同型、2 次で単射である。[三次での消滅球面のトレース](papers/sections/hodge.tex) の余核には、一枚を戻した三様体の $H^3$ が現れる。
- **境界からの復元**　[一周の移送と挿入の Euler 形式](papers/sections/variation.tex) からも一次性を得る。全型で [消滅格子](papers/sections/vanlattice.tex) を $G_0(F_d)$ に同定し、消滅球面の生成する部分圏を求めた。三つの単純楕円型では Keating の式 (7.6) の直和因子完備化後の同値を与える証明案である。[分岐後の三次交点形式](papers/sections/fieldk.tex) の余核は完備化前の特異点圏の $K_0$ となる。
- **停止付きの同定**　[鎖の変異](papers/sections/hurwitz.tex) を用いると、各成分の重複度が例外対の個数として現れる。全臨界値を含む円板と挿入を逐次爆発によって同定する第二の証明案である。[一超平面補集合](papers/sections/single.tex) の Rabinowitz 深谷圏は零ファイバーの特異点圏に対応する。
- **解消の選択**　[固有クレパント解消の分類](papers/sections/flops.tex) は、各交点で成分の重複度だけの二列を併合する。全交点で一つの全順序を使える場合が射影的な解消であり、この九型では Kähler 性とも同値になる。各交点でのフロップで同値を移すことにより、非射影的な解消にも HMS と切除の図式を拡張する。[トーラスチャートの同時実現](papers/sections/chartflops.tex) は列の先頭に現れる記号で判定できる。
- **重み付き回転**　[接触球面の頁と三つの挿入](papers/sections/hopf.tex) を比較し、[回転と同変圏](papers/sections/order.tex) を指標で記述した。次数 1〜3 で重み付き回転の位数はそれぞれ 6、4、3 である。位数 $e$ の部分群で同変化した二超平面補集合の圏には、曲面の基底変換 $w=q^e$ と三様体 $xy=q^e$ の解消を用いる。
- **次数 1〜3 の別証案**　[頁の芯](papers/sections/rootdisk.tex) を三つの有限集合の結合に同定する。挿入を決めるには、両端の圏のほかに球面性、像による厚い生成、余捻りの $m$ 乗の自明性だけで足りる。[余捻りからの自然変換](papers/sections/unfold.tex) が $q^m=w$ を与える。[完備局所環上での楕円曲線](papers/sections/goodmodel.tex) の復元と [一般点の同値の延長](papers/sections/diskglue.tex) により、個々の球面の標識と三様体の中心の計算を経ずに挿入を復元する。

### 消滅路と生成する平面

[消滅路稿 v0.14](papers/thimbles.tex) は主稿の頁と円板の同定を用いる。[定理 1.1 の証明](papers/sections/thsplit.tex) では、全九型と巻数被覆について区別路を選び、消滅球面を $hF$ の各成分で隣り合う次数の二つの直線束に移す。各成分の対の個数は重複度であり、対の順序と最初の次数を指定できる。従って、主稿定理 37.16 の二条件のうち、二円板の列に関する条件 (a) は、分割ごとに円を選んで満たせる。

次数 5 以上では [種数一の曲面の弧](papers/sections/thnode.tex) を用いる。二節点の場合、変異の軌道は無限個あるが、[定理 8.2](papers/sections/thsymmetry.tex) ではそのうち零番が幾何から来る。節点を交換する作用は三重積と次数 7 で係数の自己同型、次数 8 で符号局所系のテンソルである。[定理 7.1](papers/sections/thlinks.tex) では、補助曲面の境界の弧は、三様体の小解消で例外曲線上の次数 $-1$ の直線束に移り、頁では消える。

**三次元の平面と直線束**　[消滅路稿定理 1.2](papers/sections/throtlines.tex) は、$W_h=\{xy=f^h\}$ の任意の射影的クレパント解消 $U$ について、一つの HMS 同値でその全ての直線束を、それぞれ完全次数付きの埋め込まれた $\mathbb R^3$ で実現する証明案である。[一対ずつ貼った円環](papers/sections/thannbl.tex) の外部停止を一周させると、その段までの例外因子の全変換の和に対応する直線束が掛かる。隣り合う段の差を取れば各例外因子を取り出せる。

直和因子を加えずに圏を三角生成する [最小本数](papers/sections/thgen.tex) は、下表の通りである。任意の対象を許した下界に、上の平面だけで到達する。$h$ は鉛筆の比の巻数の被覆次数である。次数 8 では整数の $K_0$ の二捩れが一本に寄与する。

| $d$ | 1 | 2 | 3 | 4 | 5 | 6 旗 | 6 三重積 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| 最小本数 | $60h$ | $36h$ | $24h$ | $16h$ | $10h$ | $6h+1$ | $4h+2$ | $4h+1$ | $4h+1$ |

[消滅路稿定理 1.3](papers/sections/thcutprobe.tex) では、直和因子を許した生成と、点の層の判定が同じ三本の平面でできる。$hF$ が被約なら二本が最小。非被約ならどの型と被覆次数でも、二本で判定できない射影的解消を少なくとも一つ作れる。判定条件は各平面からの射の全次元が一であることで、点の層を閉埋め込みで表せるかは別の問題である。

**非射影的な解消の点**　[消滅路稿定理 1.4](papers/sections/thedge.tex) では、$I_5,I_3$ の輪で各節点の局所列を自由に選んでも、平面からの射で点の層を判定できる。元の補集合では二本が最小で、巻数被覆ではそれぞれ四本、六本で足りる。[定理 1.5](papers/sections/thobstruction.tex) では $I_2$ の非射影的解消について、どの同値でも平面の族によるそのような判定はできない。平面を固定する対称性と原点上の二本の鎖を使う。さらに一つの節点に順序を合わせた同値では、[交換での次数差](papers/sections/thdefect.tex) が $-1$ または $0$ という条件で平面に対応する直線束を決定する。

## 九型を区別する不変量とトーラス

- **圏同値を前提にしない計算**　[A 側](papers/sections/hochschild.tex) で次数環から全 9 型を区別する証明を記した。[B 側](papers/sections/hodge.tex) では解消上の微分形式から同じ階数と捩れを検査する。零ファイバーの成分数を $n$、重複度の和を $b$ とすると、原点上の有限長部分の次元は $2(b-n)=b_3(Z)$ である。
- **通常のコホモロジー**　[mirror $P=W$ の四変数等式](papers/sections/perverse.tex) と、[Gysin 写像とモノドロミーの比較](papers/sections/relative.tex) を全型で示した。閉三様体の HMS は含まない。
- **閉三様体との比較**　[二座標の和と量子周期](papers/sections/potential.tex) では同じミラーを既存の Laurent 多項式と比較する。[K3 ファイバー](papers/sections/lattice.tex) では楕円曲面の二重被覆により、Picard 格子とモノドロミーの固定格子の違いを求めた。
- **二つの生成元の同定**　[対数 PSS と完全トーラス](papers/sections/normalization.tex) で、各面の単位元の像を $x,\varepsilon_d y$ に合わせる証明案を記した。$\varepsilon_d$ は次数 4 以下で $1$、それ以外で $-1$。完全かつ次数付きの任意の三トーラスの円板ポテンシャルを、対数体積形式を符号まで保つ双有理変換によって上の Laurent 多項式に移す。原始部分に対する積の作用を [直線の二点不変量](papers/sections/lines.tex) からも直接求めた。
- **トーラスチャートの分類**　[ミラーのチャート](papers/sections/toruscharts.tex) は有理楕円曲面の開トーラスと Laurent 多項式の分解で記述できる。変異での連結性と双対多面体の格子点数を得た。圏同値と円板の比較を使うと、上記トーラスのポテンシャルも同じ変異類に属し、その非零項の指数は一次ホモロジー全体を生成する。次数 8 では、この二切断で得るチャートに現れないトーリック特殊化もある。
- **正則な頁と点の層**　[主稿の定理 35.11 と系 35.15](papers/sections/pagecharts.tex) では、正則な頁と $Y$ の同値を一つ選び、$Y$ の全トーラスチャートを二トーラス上の局所系で同時に実現する証明案を与えた。閉点の層を一つの閉埋め込みと局所系で表せるのは、次数 8 の符号対合の四固定点を除く全ての点である。必要な階数は点の次数に等しい。
- **頁の点を判定する thimble**　[主稿第 35.8、35.9 節](papers/sections/pagetests.tex) では、次数 8 の四点も含め、$14-d$ 本の thimble からの射がそれぞれ全次元一であることが、点の層のシフトを特徴付ける。これらを一本ずつ保つ自己同値は、一様シフトを除き、次数 1、2、8 の対合以外にはない。さらに一般の指標を付けた二トーラス一つで対合も除ける。帯の移送と安定化を増強付き関手として比較する。[定理 35.25](papers/sections/pagelines.tex) では各段の例外列の巡回から、任意の直線束を一本の thimble で実現する。点の層の判定だけなら二本で足り、複素係数でこの本数は最小である。
- **三様体の点と解消**　[主稿第 35.10、35.11 節](papers/sections/threepoint.tex) では、解消上の点の層を、巻数被覆と非射影的解消も含め四つの直線束からの射で検査する。$d\ge5$ で元の補集合なら二つでよい。この検査で、同値がスキームの同型から来るかどうかも、直線束とシフトを除いて判定できる。射影的な場合は上の [超平面切断](papers/sections/thcutprobe.tex) で平面三本に減らせる。非射影的な場合の四つは完全包の中の標識である。
- **完全トーラスの構成**　[成分の選択と円板](papers/sections/realization.tex) で、標準の Laurent 多項式の順序付き分解を九型で計 53 通り、追加の二型で計 6 通り実現する証明案を記した。特異値の内外の選択、最大値原理、量子周期を用いる。HMS の証明案には依存しない。この数は同位類の数を表さない。
- **正則な円環と多角形**　[主稿定理 37.4、系 37.8](papers/sections/pagemono.tex) は HMS の証明案から、一方が単項式の対を全チャートで実現し、同じ端での局所系の対応を求める。閉三様体内でシンプレクティック同型で移り合わない無限族を九型で得る。[定理 37.9](papers/sections/polyorbits.tex) では、積 $P_SP_T$ は辺の格子長が高さで割り切れる多角形の正規化された多項式に型ごとの定数を足したものと判定する。長さと高さの比の和は $12-d$、法線の生成する格子の指数は次数 8 で 2、ほかで 1 である。次数 7 ではどの式にも無限個の開集合が対応し、補集合内で Hamilton 同位類を区別できる。両方が非単項式の対を任意の多角形で実現する問題は残る。
- **両端の点と一つの同値**　[主稿定理 37.11、系 37.15](papers/sections/globalpage.tex) は、一つの大域的な圏同値で、二つの正則円環から作った三トーラスの普遍局所系をミラーの点の層の族に同時に移す証明案である。二つの端で同じ対象を与える条件は、頁の点 $p$ の一致と円周の指標の関係 $zz'=\varepsilon_d f(p)\ne0$。巻数の $h$ 重被覆では右辺が $h$ 乗になる。中心の原点上の点はこの構成の外にある。
- **二つの円板の間のトーラス**　[主稿定理 37.16](papers/sections/middle.tex) は、両因子が同時に消える場合にも使える十分条件を与える。[消滅路稿系 6.1](papers/sections/thsplit.tex) で零因子 $F_A,F_B$ に合わせて臨界値を二組に分けられる。さらに間の円の移送が頁のトーラスを Hamilton 同位まで保つと仮定する。ミラー側では線束 $\mathcal O_Y(-F_A)$ の零切断を除いた開集合が現れる。$F_A$ 側の成分を先に吹く解消で、局所系はこの開集合の点の層に移り、二つのポテンシャルは $zA,B/z$ となる。
- **因子の重複度と移送の障害**　[主稿定理 37.20](papers/sections/partial.tex) では、ポテンシャルを求めるには、点の層の族を表す頁のトーラスが Hamilton 同位まで戻れば十分である。二つの円板で対の列への変異を要求せず、例外列の Euler 行列と各曲線の一般点の交代長を使う。系 37.25 は、次数 1〜4 で $\ell$ 枚分の回転がチャート内の全ての点の層を保つ条件を、チャートが会う各腕での $p_i\mid\ell$ と決める。幾何的に戻るための必要条件である。
- **一周で戻るチャート**　[消滅路稿定理 1.6](papers/thimbles.tex) の証明案では、次数 1〜4 で、指定した一群を一周して Hamilton 同位まで戻る二トーラスの代表があることと、チャートが全ての腕を避けることが同値になる。これは $j^*F$ が $m=6,4,3,2$ で割り切れる条件でもある。次数 3, 4 は [自由な被覆](papers/sections/thdescent.tex) を使う。次数 1, 2 は [重み付き回転と対合](papers/sections/thweightedreturn.tex) から始め、[トーリック曲面の同変平滑化と円板の極限](papers/sections/thsmoothrotation.tex) により実現する。回転の真部分群での十分性は別問題である。
- **三角形と開集合の数**　次数 1〜3 では、[消滅路稿定理 19.8](papers/sections/thtriangles.tex) が腕を避けるチャートを三価の木で記述する。三角形は Markov 型方程式の解で決まるが、同じ三角形に複数の開集合がある。次数 2 の四つの開集合を区別するために、座標交換と符号反転の交換子を商スタックの単純層で測る。
- **両因子を指定する**　[消滅路稿定理 1.7](papers/sections/thsuspend.tex) は、各 $1\le\ell<m$ と腕を避ける各チャートに対して、商スタック上で臨界値の群を順に貼り、両方のポテンシャルが零になるときも解消上の点を指定する。次数 1〜3 では単元を除く全ての非自明な因子分解が得られる。次数 1〜4 のそれぞれで、両因子の Newton 多角形が二次元であり、閉三様体内でシンプレクティック同型で移り合わない [三トーラスの無限族](papers/sections/thinfinite.tex) を得た。次数 1, 2 の標準式の二開集合については [系 21.5](papers/sections/thsuspend.tex) を参照。
- **途中の各段の点を同じ同値で実現する**　[消滅路稿定理 1.8](papers/sections/thsuspend.tex) では、巻数の $h$ 重被覆ごとに、両端を含む全ての整数 $0\le a\le h$ で、$x=f^a z,\ y=f^{h-a}/z$ の点の族を三トーラス上の局所系で表す。$f=0$ でも $z$ の違いと段の違いは解消上で残る。全九型の全ての頁のチャートに使える。次数 1〜4 では腕を除いた頁のミラーの全チャートで、それぞれ $1/6,1/4,1/3,1/2$ 刻みの段を併せて実現する。次数 1, 2 で上記二つの開集合を使うと $2(mh+1)$ 個の Hamilton 同位でない三トーラスとなる。[二通りの切断](papers/sections/thtwocoords.tex) で共通の帯の関手を使う。ここでの分数は因子の重複度に掛ける数であり、関数の分数冪を選ぶ必要はない。
- **一点を一つの閉ラグランジュで表せる範囲**　[消滅路稿定理 23.1](papers/sections/thnormal.tex) で、どの同値でも巻数の作用は向きを除き同じになる。[定理 24.1](papers/sections/thpointloc.tex) によれば、点の層が一つの閉完全次数付き埋め込みで表せれば、三トーラスに階数一の局所系を付けたものであり、点は $\mathbb G_m$ の固定点を避けて頁のチャートに射影される。重複度一の成分の滑らかな部分と、次数 1〜4 の中央成分の他成分を除いた部分では、定理 1.8 の同値について十分でもある。[定理 25.1](papers/sections/thchartloc.tex) では、この必要条件と三次元のチャートに入る条件との差を決定する。差は二節点の局所列が異なるとき、両節点上の指定した軌道に現れる。
- **次数 6 以上の四型での一点の実現**　[消滅路稿定理 1.9](papers/sections/thallpts.tex) では、射影的でない解消も含め、各解消で一つの HMS 同値を選ぶと上の必要条件が十分にもなる。[平滑化した頁のトーラス](papers/sections/thtoric.tex) が、[二つずつ集めた臨界値](papers/sections/thcluster.tex) を回ると戻ることを使う。標準の因数分解ごとに三トーラスを取り、全ての指標で点の層になる範囲を局所列で決める。二節点で順序の異なる解消には、三次元チャートに属さず三トーラスで表される点がある。
- **全指標を点の層にする同値の最小個数**　[定理 29.1](papers/sections/thchartbound.tex) は、この四型で固定した $(h+1)^n$ 族を調べる。$n$ は零ファイバーの成分数。同値を自由に選んでも一度に $nh+1$ 族以下である。全てを覆うには終域も選び直せば $n=2$ で $h+1$ 個、$n=3$ で $(1+q+\cdots+q^h)^3$ の中央係数個の同値が必要十分。$h\ge2$ で一つの解消に固定すると全てを覆うことはできない。
- **節点ごとの復元**　[消滅路稿定理 30.1](papers/sections/thpointflop.tex) は通常二重点で、直像が一点の層となる複体を調べる。負次数の自己射がなく、零次で単純で一次自己射が非零なら、点の層に移すためのフロップの符号付き回数が一意に定まる。必要な回数の差の絶対値が $d>0$ なら、二対象の間の射の全次元は $8d$。系 30.5 では次数 5 以上、$h=1$ で主稿定理 37.20 の帰還条件 (b) だけから、ある解消と同値で懸垂を点の層の族に移す。帰還そのものの存在とは区別する。
- **分解を固定した最小交点数**　[消滅路稿定理 31.1](papers/sections/thmanytwists.tex) は次数 6 以上の四型と全ての巻数被覆で、両端を除く標準の分解ごとに三トーラスの無限列を作る。指定した二群の臨界値を交換する往復の回数差の絶対値が $u>0$ のとき、横断的な Hamilton 同位代表の最小交点数は $16u$。下界は節点上の指標の Floer コホモロジー、上界は底の $4u$ 個の交点と頁での四交点による。$h=1$ では二つの円板ポテンシャルがそれぞれ等しい。HMS を使う証明案である。
- **次数 5 の頁の自己同値**　[消滅路稿定理 32.5](papers/sections/thpentagon.tex) は、二元を結ぶ帯を伴う鉛筆のループの移送で、帯の安定化を通して頁の増強付き自己同値を全て得る。次数の選択を許す。五角形の反射を与える移送は全体の圏でシフトを除いても無限位数になる。[定理 33.2](papers/sections/thpentshift.tex) は $h=1$ で、全ての解消での一点の実現を、一つの三トーラス上の一つの指標で頁への直像が節点の層となり、$x,y$ が零になる例の存在に帰着する。
- **次数 5 の被覆前の一点の実現**　[消滅路稿第 34 節](papers/sections/thpentmodel.tex) では特異な頁の二頂点で平行な二本ずつの付着を与え、円板を数えた三トーラスでその一例を構成する。[定理 35.1](papers/sections/thpentcharts.tex) は任意の固有解消で一つの同値を選び、巻数作用の全非固定点を実現する。各節点の標準チャートとその八通りの分解から計 40 個の互いに Hamilton 同位でない三トーラスが得られる。全指標を一つの同値で点の層に移せるのは最大 30 個で、同じ解消への二つの同値で全てを覆える。
- **次数 5 の全巻数被覆**　[消滅路稿第 36 節](papers/sections/thchainprobe.tex) で鎖の上の点の位置を切断で検査し、[第 37 節](papers/sections/thpointeddisk.tex) で節点の層に移る円板の対象を分類する。[定理 38.2](papers/sections/thpentcover.tex) は各固有解消への同値を一つずつ固定して全非固定点を実現する。五つの標準チャートで $5(h+1)^3$ 個の三トーラスを得る。このうち全指標を点の層に移せるのは一つの同値で最大 $5(2h+1)(h+1)$ 個。終域を選べば全てを覆う最小個数は $h+1$ である。
- **一つの解消に固定する効果**　[定理 38.3](papers/sections/thpentcover.tex) では、次数 5 の全ての族を覆える一つの終域があるのは $h\le9$ のときに限る。五角形の対称性と $x,y$ の交換による二十通りに帰着する。必要な同値の個数は解消によって異なり、$h=4$ では有限なら最大 13 個、$5\le h\le9$ では最大 20 個となる。極値の証明に [有限列挙](checks/pentagon.py) を用いる。
- **同じポテンシャルを持つ無限列**　[基底の円の捻り](papers/sections/twisting.tex) で、九型と三次元二次曲面のそれぞれに、二つのポテンシャルがともに同じ完全トーラスの列を構成した。補集合内ではラグランジュ同位、一成分を戻すと Hamilton 同位である。補集合の圏で局所系の族を比較し、弧の上の対象との Floer 階数 $4(2n+1)$ から補集合内の Hamilton 同位類を区別する証明案を与えた。HMS の証明案を使わない。
- **元の三次型との関係**　[比例する二成分](papers/sections/proportional.tex) まで広げると $\mathbb P^3$ の三次曲面と平面、三次元二次曲面の二次切断と超平面が加わる。連結有限被覆も含めて分類し、ミラーのチャートを二つの付値で記述した。二次曲面二枚では完全かつ次数付きにならない Pascaleff–Tonkonog のトーラスは三次曲面と平面では実現できる。

## 鉛筆の作用と三トーラス

[鉛筆の作用稿 v0.5](papers/pencil-actions.tex) の定理 1.1 は、全九型と全ての巻数の巡回被覆で、二つの自由群の直積 $\mathrm F_2\times\mathrm F_2$ を完備化のシンプレクティック写像類群と wrapped 深谷圏のシフトを除いた自己同値群に埋め込む証明案である。[二つの端の積](papers/sections/paends.tex) と [消滅球面の二組](papers/sections/pafree.tex) には三様体の HMS を使わない。[定理 4.1](papers/sections/paparity.tex) では同じ四つの小周回について、被覆次数 $h$ が奇数なら各生成元の整数ホモロジーへの作用の位数は $2h$、偶数なら有理三次ホモロジーへの表現は忠実である。コンパクト台の写像類は主張しない。

[定理 5.1、5.2](papers/sections/pacharacter.tex) では、停止付き円板の Euler 行列 $A$ と被覆変換 $t$ を使い、各作用を $I-e_i(A+tA^{\mathsf T})_{i,*}$ で記述する。奇数次では上の直積の作用の核は各生成元の $2h$ 乗で正規生成される。[定理 6.3](papers/sections/pazariski.tex) では一方の端を動かす全ての小周回を取り、自明な被覆指標を除いた実 Zariski 閉包の単位成分を求める。$l$ を臨界点数とすると、$-1$ 固有部分には $\operatorname{Sp}_l(\mathbb R)$、残る逆数対ごとに $\operatorname{SU}(l/2,l/2)$ が現れ、これらの直積となる。

[定理 7.1](papers/sections/pakgroup.tex) は、直和因子を加える前の wrapped 深谷圏の $K_0$ でも同じ核と単位成分を与える。以上に三様体の HMS は使わない。**系 7.2、7.3** は HMS と K 理論稿のもとで、ミラーの完全複体の圏に中心上の線形自己同値を与える。

[定理 9.1](papers/sections/paaxis.tex) は、その自己同値を記述する証明案である。$S$ を一つの臨界値の周りに正に動かすと、$S$ へ向かう thimble $A_\delta$ による $\operatorname{Perf}(\mathbb C[x])$ からの球面関手の捻りが作用する。$xy=f$ の解消で $A_\delta$ の台は $y=0$ に含まれる。[三停止の三角](papers/sections/pabands.tex) で評価射を求め、[円板の双対例外列](papers/sections/pareconstruct.tex) から $x=y=0$ の上まで同定する。巡回被覆では $x$ にも作用する同変化を取る。$T$ を動かすときは軸を交換する。

[定理 12.1](papers/sections/paframe.tex) と [定理 15.1](papers/sections/paproper.tex) は、被覆の各一枚で全臨界値を含む円板を動かし、枠付き組紐群 $\mathbb Z^h\rtimes\mathrm B_h$ を圏の自己同値群と完備化の写像類群に埋め込む証明案である。忠実性には主稿、閉完全ラグランジュ稿と組紐稿を使う。[定理 14.1](papers/sections/patotal.tex) では $S$ 側の小周回の積から被覆変換を除くと、一枚ずつの自転の積になる。$h>1$ では全体の回転 $\Omega_h$ と異なる。[定理 16.1](papers/sections/paframelattice.tex) は整数ホモロジーと直和因子を加える前の $K_0$ への作用の核を $\langle\Omega_h\rangle\times[\mathrm P_h,\mathrm P_h]$ とする。$\mathrm P_h$ は純組紐群である。写像類の積の公式とこの核の計算には三様体の HMS を使わない。

[定理 1.2](papers/sections/patori.tex) は主稿の HMS とチャートの同定を使う。一方が単項式である任意の対を固定して、二枚の補集合で Hamilton 同位でなく、一枚を戻すと Hamilton 同位となる閉完全三トーラスを無限個得る。一般の指標での対象は同型でも、ある指標で球面捻りにより点の層の台が曲線に広がる。

## 一枚を戻す操作と係数体

- **二枚と一枚の関手**　[解消の相対特異点圏](papers/sections/excision.tex) を使い、一枚を戻す商と Rabinowitz 圏への標準関手を一つの引き戻し図に記述する。解消からの押し出しで消える部分が、一枚を戻した圏の固有対象に対応する。全 9 型と任意の巡回分岐次数が対象である。
- **一枚と二枚での反射性の違い**　[反射性稿 v0.3](papers/reflexivity.tex) は、滑らかな圏の射が有限個の負の偶数次の Hochschild 類の上で有限生成なら、固有対象の上の擬完全加群から全体が復元できることを示す。標数零の全九型と全ての分岐次数で [一枚の側の反射性](papers/sections/rfperiod.tex) を HMS を使わずに導く。主稿のミラー同値を用いると、 [一枚を戻す関手](papers/sections/rfpairs.tex) が解消の押し出しの核への制限米田関手になる。これに対し、[二枚での障害](papers/sections/rffinite.tex) は HMS を使わず任意の連結有限被覆の半反射性を否定する。三次の族による復元では基底上の情報も使う。
- **Reeb 流の一周と射の増分**　[定理 4.1](papers/sections/rfbesse.tex) は周期的な接触端と閉軌道の次数差から負次数の中心作用を作る。[補題 5.1、5.2 と系 5.3](papers/sections/rfaction.tex) で、一周を加える写像の錐を有限段で計算し、余芯の射の次元の一周ごとの増分を自由階数で表す。[命題 6.3](papers/sections/rfperiod.tex)、[命題 7.2](papers/sections/rfpairs.tex) から、円板のミラー計算を仮定すれば幾何的な周期元は $y^h$ の零次単元倍である。
- **Viterbo 制限と切断の商**　[反射性稿の定理 1.4](papers/sections/rftransfer.tex) は、一停止円板と正則円環への切断に対し、全九型の一枚を戻す商を増強付き Viterbo 関手と比較する。[有限部分で安定化を揃える命題 9.2](papers/sections/rfstrip.tex) により、両側の安定化を同時に選べば一致するという HMS によらない証明案。任意の積の選択の独立性は仮定しない。閉弦の移送には [円周作用稿の別の比較](papers/sections/cyctransfer.tex) が必要である。
- **固有対象の生成の段数**　[定理 2.6](papers/sections/rflength.tex) と [系 8.3](papers/sections/rfgeom.tex) は、負二次の作用が零となる最小の冪で、一枚側の固有対象を作る拡大の段数を上下から評価する。幾何的生成が成り立つ場合、全ての埋め込み閉対象は有限の生成系から一様に有界な段数で作れる。固有対象全体では、全ての埋め込み閉対象と有限階数の局所系を使っても一様な上界がない。
- **分岐と零因子**　[一枚を戻す操作](papers/sections/branched.tex) と戻す切断に沿う $h$ 重巡回分岐被覆に対して、ミラーの $x^h=0$ の $\mathbb G_m$ 同変特異点圏を用いる。[重みごとの射の比較](papers/sections/weights.tex) から $y\ne0$ への制限が Rabinowitz 圏への標準関手になる。次数 1〜3 では [Brieskorn–Pham 型の別表示](papers/sections/pham.tex) とも比較した。
- **一枚を戻した後の分類（複素係数）**　[負二次の元の作用](papers/sections/shfill.tex) と [境界の周期軌道](papers/sections/reeb.tex) により、分岐後の Rabinowitz Floer 群の次元は全次数で $3h+n-3$ と得られる。wrapped 圏では各 $h$ で 7 同値類が残る。$I_2$ を持つ 3 型は第二 Betti 数が異なるが同値になる。
- **係数体と直和因子**　[曲面の標識](papers/sections/rational.tex) と [節点の剰余体](papers/sections/fielddisk.tex) を用い、二枚と一枚の同値を有理数上で構成する証明案を得た。一枚を戻した後、任意の分岐次数 $h$ で同値類は有理数体上で 9、実数体上で 8、複素数体上で 7 となる。[Grothendieck 群](papers/sections/fieldk.tex) の行列式が節点の交換を検出する。代数閉体上で Rabinowitz 圏の $K_0$ の捩れは $(\mathbb Z/h\mathbb Z)^2$ である。
- **重複ファイバーの平方類**　[重複ファイバー稿 v0.4](papers/multiple.tex) は、標数零の任意の体で、二節点の置換と成分の線束の平方根の置換を使い、一枚を戻した後の wrapped 圏と Rabinowitz 圏の完全包を全分岐次数で分類する証明案である。$h\ge3$ では両者が一致することが必要十分である。$h=2$ で二節点が分裂するときは、[片側のシフト](papers/sections/mulglue.tex) で二つ目の平方類の符号を変更できる。$\mathbb Q(\sqrt{-3})$ 上では $h=1,2$ で 8 類、$h\ge3$ で 9 類となる。$\mathbb Q(\sqrt{-15})$ 上では $h=1$ で 8 類、$h\ge2$ で 9 類に分かれる。
- **直和因子を加える前の圏**　[停止解除と開制限](papers/sections/multw.tex) を三角圏の段階で比較した。[同値類の表](papers/sections/multri.tex) では $h=2$ の符号の例外が消え、$\mathbb Q(\sqrt{-3})$ で 9 類になる。余芯の群は $H^3$ に同型で、[固有対象との Euler 形式](papers/sections/muldual.tex) は完全包で行列式の絶対値が二節点が共役なら 2、他は 1 となる。

## 有限被覆と整数の格子

- **二つの開制限と固有台**　[定理 30.6〜30.7](papers/sections/chern.tex) は $xy=t^h$ の解消 $U$ で、$x$ を逆にすると消える $K_0(U)$ の格子を $H^3(X_{1,h};\mathbb Z)$ に同定する。両方の開制限で消える格子を固有台からの像で割ると $(\mathbb Z/h)^2$ となる。Hochschild ホモロジーの二軸は中心上の捩れの台から順序を除いて復元できる。
- **円周作用と Chern 指標**　[定理 30.9〜30.11](papers/sections/chern.tex) では、$K_0(U)$ の複素化が負巡回ホモロジーから来る零次の Hochschild 類の重み零部分と一致する。外微分で閉じていても持ち上げに二段目の障害がある。一枚を戻した後は、その圏の $K_0$ の複素化が持ち上がる全ての零次の類を与える。$b$ を零ファイバーの重複度の和、$n$ を相異なる成分数、$\delta$ を双対グラフの第一 Betti 数とすると、この次元は $2bh-n-1+\delta$ で、全体での余次元は $h-\delta$ である。
- **圏の形式変形**　[別稿 v0.3](papers/deformations.tex) は曲率を許した Hochschild コチェインによる変形のうち、零次と一次の全ての類が各段で持ち上がるものを調べる。特殊ファイバーを固定してゲージで割ると、[三つの鉛筆](papers/sections/dfpencils.tex) と残る六型の定数族が普遍となる証明案を得た。巻数の被覆を含め、主稿の同値で接空間は通常の $H^2$ からの定数軌道の像となる。定理 1.3 では、[二形式で円板を重み付けした余芯の圏](papers/sections/dftwist.tex) に対し、[動く内部標点](papers/sections/dfincidence.tex) と [両側加群の持ち上げ](papers/sections/dfmorita.tex) により、形式座標の取り替えの下で各冪零商上の完全包を鏡の完全複体に同定する証明案を記した。定理 1.4 は [トーラスの円板](papers/sections/dftori.tex) と [二出力の演算](papers/sections/dfvolume.tex) から、[形式座標の指数関数表示](papers/sections/dfextension.tex) を次数 6 の節点の置換まで与え、単位に対応する三形式の倍率が形式変数によらないことも示す。非零の複素パラメータへの特殊化は主張しない。
- **円周作用の全次数**　[別稿 v0.5](papers/cyclic.tex) は [形式近傍の二段目の微分](papers/sections/cycformal.tex) から、両方のミラーでの負巡回ホモロジーを全次数で計算する証明案である。主稿の HMS を用いると、[定理 1.1](papers/sections/cycdilation.tex) で二枚の補集合と巻数の被覆には cyclic quasi-dilation がなく、一枚を戻した $X_{1,h}$ では Zhou の次数が $h=1,\ d\ge5$ のとき 1、他は 2 となる。後者には通常の quasi-dilation もない。[定理 1.4](papers/cyclic.tex) では、定数軌道の高次の項を許す semi-dilation の最小次数は $(d,h)=(7,2)$ でだけ 2 から 1 に下がる。次数 7 の $h>1$ では、変形稿の形式的な HMS と体積形式の規格化、[二形式の重みと定数軌道の比較](papers/sections/cycincidence.tex) も用いる証明案である。

- **移送と定数軌道**　[定理 8.3](papers/sections/cyctransfer.tex) では、円環を切って得た部分領域への閉弦の Viterbo 移送を、$h>1$ の全型と $h=1$ の三重積・次数 7 以外で圏の商から決定する。次数 7 の非自明な被覆では、定数軌道からの写像が一つの負巡回類の留数に帰着する。[形式変形の三形式を Getzler 接続で微分した類](papers/sections/cycconnection.tex) については、留数の係数が $2(t+15)/(10-7t)^2\bmod t^{h-1}$ となる。
- **定数軌道と余芯の指標**　[定理 11.2](papers/sections/cyclattice.tex) で二枚側の定数軌道が周期化後に同型となる既知の結果を使うと、負巡回の自由部分での余核は次数 7 に限り二次と三次に各一次元になる。一枚側では三次の定数軌道からの余核に $K_{-1}(hF)$ が現れる。[定理 12.4](papers/sections/cyctrace.tex) は Lazarev の定理 1.8 をこの設定で負巡回 Chern 指標まで持ち上げる証明案である。さらに次数 6 での対称な鉛筆を用いて二次の定数軌道も決め、[系 11.6](papers/sections/cyclattice.tex) で正部分のホモトピー固定点を計算した。
- **一枚を戻す商関手**　[定理 7.1〜命題 7.5](papers/sections/cycresidue.tex) は、留数から全次数の Hochschild・負巡回ホモロジーの写像の階数を与える。三次の $p(t)\Omega$ の像は通常では $t^h$、負巡回では $t^{2h-\delta}$、さらに $u$ を掛けると $t^{h-\delta}$ を法とする。中心の像は $\mathbb C[t]/(t^h)$ で、二次と三次の Hochschild **コホモロジー** は全射である。開閉写像による鎖の商と閉弦の移送の可換性は用いない。
- **低次数から一般の指数列へ**　[Brieskorn–Pham 稿 v0.1](papers/brieskorn.tex) は一枚を戻した次数 1〜3 の [三次の計算](papers/sections/bpcompare.tex) を行列因子分解側から再現する。さらに $\sum_i1/a_i>1$ のとき、整数次数付き HMS (H) のもとで $D=\mathrm{SD}=\max_{j\ge0}(j-\sum_i\lfloor j/a_i\rfloor)$ となる証明案を与える。最短周期とその指数を固定しても全周期での最小指数は変わり得る。指数 2 を含む一般の (H) については [適用範囲](01_research_notes.md#brieskornpham-型と最小指数) に留意する。
- **被覆への拡張**　[単元の根と巻数](papers/sections/covers.tex) では $t=s^h$ に対して $xy=f_d^h$ の解消を取り、次数 8 の基本群の捩れから来る被覆も扱う。[中心の一般点](papers/sections/torelli.tex) の楕円曲線と二つの付値によって、連結有限被覆を含めた圏の同値類と自己同値の中心への像を記述した。
- **余芯で測る整数の群**　[代数的 K 理論稿の定理 7.4、7.10](papers/sections/kviterbo.tex) は、三様体の HMS を使わず、九型の全ての連結有限被覆 $V$ と標数零の体 $k$ について $H^3(V;\mathbb Z)\simeq K_0(\operatorname{Tw}\mathcal W(V;k))$ を得る証明案。巻数の被覆では、円板と正則円環への二つの Viterbo 制限がこの群を直和に分ける。次数 8 の位数 2 の元は後者で検出する。これは圏の直和分解を意味しない。
- **トーラスと正則円環への制限**　[定理 7.11](papers/sections/kchart.tex) では、閉完全次数付きトーラスの余接束への Viterbo 制限は、普遍局所系への射の Laurent 環上の双対となる。三様体の HMS の下で [定理 7.13、系 7.15](papers/sections/kannopen.tex) は同じ一つの圏同値を使い、両端の正則円環への制限を $x\ne0$ と $y\ne0$ への開制限に移す。原点上の共通核を除いた圏を $xy=f_d^h$ で貼り戻す。いずれも複素係数での証明案。
- **直和因子を加える前の同値**　[代数的 K 理論稿 v0.10](papers/k-theory.tex) は上の対応の下で $\operatorname{Tw}\mathcal W(X;k)\simeq\operatorname{Perf}(\widetilde W_d)$ を得る証明案。標数零の任意の体で [全連結有限被覆の商スタック表示](papers/sections/kdeck.tex) を与え、[次数 8 の二系列](papers/sections/kextra.tex) も含めて $K_0$ を整数の $H^3$ と同定する。[余芯の持ち上げ](papers/sections/ksheets.tex) を使い、全有限被覆で同時に [引き戻しと移送](papers/sections/kdescent.tex) を保ち、[余芯の写像を実現する比較](papers/sections/kmark.tex) をスペクトルの上で選べる。[ミラーの計算](papers/sections/kblow.tex) と [補集合・被覆のホモトピー型](papers/sections/kcoch.tex) は HMS を仮定しない。
- **固有対象の包含**　[閉埋め込みの基本類と Euler 数](papers/sections/keuler.tex) から、三重積と次数 7 では複素係数で巻数の全被覆について、全ての閉完全次数付きラグランジュと有限階数局所系から固有対象を生成するには直和因子が必要だと分かる。[交点形式](papers/sections/kpair.tex) でその偶奇の障害が wrapped 圏の $K_0$ に残るのは偶数次のときである。[次数 8 の別系列](papers/sections/kaxes.tex) では、同じホモトピー型でも三次交点形式の階数が異なる例を得る。いずれも上の対応に基づく証明案である。

- **固有対象の三角生成**　標数零の体 $k$ で、閉埋め込みと全ての有限階数局所系の類で固有対象の $K_0$ を割る。[K 理論稿の定理 16.1](papers/sections/karithmetic.tex) はこの商を与え、そこで零となることが直和因子を加えずに生成できるための必要十分条件であるとする証明案である。三重積と次数 7 では順に $\Delta=-3,5$ と置く。

| 型と係数体 | 被覆前 | 巻数の $h\ge2$ 重被覆 |
|---|---|---|
| 三重積と次数 7 で $\sqrt\Delta\in k$（複素係数など） | $\mathbb Z^3$ | $\mathbb Z$ |
| 三重積と次数 7 で $\sqrt\Delta\notin k$（有理係数など） | $\mathbb Z^2\oplus(\mathbb Z/2)^3$ | $0$ |
| 他の七型 | $0$ | $0$ |

[被覆前の位相型](papers/sections/universaldisks.tex)、[三球面による生成](papers/sections/triangles.tex) と [原点外の生成](papers/sections/away.tex) を使う。非自明な被覆での整数は、三トーラスとの Floer 複体を局所系の族として取った [二点での交代長の差](papers/sections/kprobe.tex) である。被覆前の二節点が共役な場合、中心の原点上に非零成分のある埋め込みは階数一局所系では得られない。階数二なら厚く生成できる。

**生成に必要な局所系の階数**　[定理 16.10、16.12](papers/sections/kpoints.tex) では、上の商で零になる各固有対象について、中心の台の各閉点の次数の最大値までの局所系で三角生成でき、これが最良となる証明案を得た。例外は表の共役の場合の被覆前の原点で、次数 1 の代わりに 2 を使う。従って幾何的対象の三角包全体に対する最小の一様上限は $\mathbb C$ で 1、$\mathbb R$ で 2 であり、$\mathbb Q$ では有限の上限はない。正則円環の積を用いて一つの埋め込みで点の層を表す場合、必要なのはその点自体の次数である。次数 8 の四固定点と円周の指標の積の上では、階数を上げても一つの埋め込みでは表せない（同定理 16.8）。

## 接触境界と充填

- **接触境界と充填**　[境界稿 v0.1](papers/boundary.tex) は [境界のモノドロミー](papers/sections/bdmon.tex)、[有限位数の回転](papers/sections/bdfinite.tex) から交点形式の余核を HMS と独立に計算する。比例型を含む 11 型の全連結有限被覆について、境界の整数ホモロジーと三重カップ積の符号数の絶対値で接触境界を分類する。[次数 6 の二型](papers/sections/bdcontact.tex) では同じ巻数の被覆の境界が接触同型になる。充填の Euler 標数も加えると [開多様体の固有ホモトピー型と整数次数付き Liouville 変形型](papers/sections/bdclass.tex) が決まる。主稿の証明案を用いると圏同値類の分類と一致する。
- **正分解の長さ**　[境界捻り稿 v0.3](papers/factorizations.tex) では [二本の擬正則球面と反標準曲線との交点](papers/sections/faclines.tex) を追い、[評価差の次数](papers/sections/facarea.tex) を衝突の個数と根系の反射の両方で計算する。境界のファイバー捻りの $h$ 乗の正分解の長さは、次数 1〜5 で順に $60h,36h,24h,16h,10h$、次数 6 で $4h,4h+2,\ldots,6h$、次数 7 と 8 で $4h$ に限られる。消滅格子と球面類も HMS に依存しない証明案を得た。次数 6 の実現は Oba による。[輪を開いた被覆](papers/sections/faccover.tex) と [同変な微分](papers/sections/factrace.tex) から $I_n$ の球面捻りの符号付き長さを求め、[高次数でミラーによる別証](papers/sections/facsymp.tex) を与える。
- **正分解からの充填**　[二成分の輪の正分解](papers/sections/facfree.tex) では球面対象の列が Hurwitz 移動で標準列となる。[挿入関手の同定](papers/sections/facdisc.tex) を用いると、[次数 6 の混合した充填](papers/sections/facfill.tex) の円環のミラーは $xz=(w-3)^a(w-2)^b$ の解消となる。$a+b=h$ の $h+1$ 組が同じ接触境界を持ち、互いに異なる圏を与える。任意の正分解については [消滅球面の整数格子](papers/sections/facarcs.tex) と [中心・ホモロジー・直和因子完備性](papers/sections/faclocal.tex) を参照。複素係数で一超平面補集合とその巡回分岐被覆は、次数 1〜4 で有限錐までの圏がすでに直和因子完備、次数 5〜8 で完備化により $K_0$ の自由階数が一増えるという証明案である。

## 解消の自己同値と正則円環

[組紐と相対自己同値の別稿 v0.1](papers/braids.tex) は、任意の滑らかな準射影曲面上で零因子の被約台が連結な単純正規交叉である $xy=g$ を扱う。[横断面での復元](papers/sections/liftbraid.tex) と [貼り合わせ](papers/sections/globalbraid.tex) により、特異模型からの引き戻しとその上での台を保つ同値を、交点と成分に付けた組紐で分類する証明を記した。交点で他の色を消すと成分の組紐が残る。重複成分が $(-2)$ 曲線なら [台を仮定しない群の中心](papers/sections/centerbraid.tex) も計算できる。

[9 型での応用](papers/sections/mirrorbraid.tex) は主稿と閉完全ラグランジュ稿の対応に基づく。次数 1〜4 または被覆次数 $h\ge2$ なら、正則円環からの関手を保つ群の中心は円板の回転が生成する無限巡回群である。台を保つ部分群で回転の $q$ 乗根（$q\ge2$）が存在するのは $q\mid h$ のときと、次数 1〜4 で $q=2$ のときに限る。[鉛筆の作用稿の系 13.3](papers/sections/pacable.tex) では枠付き組紐の像での存在条件が $q\mid h$ となり、これらの次数の根を幾何的に実現する。

[鉛筆の作用稿の定理 17.1](papers/sections/paroot.tex) は、台の条件を外したときの幾何的な冪根を構成する。$m_d$ を次数 1, 2, 3, 4 で順に 6, 4, 3, 2、それ以外で 1 とする。$q/\gcd(q,h)\le m_d$ なら、特殊な鉛筆の有限対称性と付着側の回転から、切れ目の正則円環を固定する $q$ 乗根を得る。例えば三次三様体で $h=1$ のとき、三乗根は台を保つ群のどの共役にも入らない。[定理 18.1](papers/sections/paroottrace.tex) は全ての冪の指標を求め、$q\nmid h$ なら平方根も枠付き組紐のどの共役にも入らないことを示す。写像類としての冪の等式、ホモロジーと直和因子を加える前の $K_0$ の指標には三様体の HMS を使わない。この十分条件はあらゆる幾何的な冪根の分類ではない。

## 閉完全ラグランジュと係数体

[別稿 v0.11](papers/lagrangians.tex) は一枚を戻した $X_1=Z\setminus T$ を扱う。次数 6 の三重積、次数 7、次数 8 は複素係数の完全包が同値である。一方 [節点への半線形作用](papers/sections/galois.tex) を追うと、有理数係数の $\mathrm{SH}^0$ は順に $\mathbb Q(\sqrt{-3}),\mathbb Q(\sqrt5),\mathbb Q^2$ と得られる。従って有理数係数では 9 型を区別できる。[Viterbo 制限と向き二重被覆](papers/sections/augmentation.tex) を用いると、初めの二型には閉完全ラグランジュ部分多様体が存在しない。二枚の補集合にもラグランジュ有理ホモロジー三球面はない。次数 5 と旗多様体では、一枚の補集合の閉完全次数付きのものは連結なら $S^3$ に限る。[局所系と正標数の検査](papers/sections/closedlag.tex) を用いる。これらは主稿の高次数の計算に基づく証明案である。

これら二つの非存在例を除く 7 型に対し、[斉次な方程式のモノドロミー](papers/sections/compgen.tex) と [消滅球面の構成](papers/sections/spheres.tex) から、一枚の補集合と任意の巡回分岐被覆の固有対象を、実際の閉完全ラグランジュと局所系で厚く生成する。生成の証明案は代数的ミラーの同定に依存しない。さらに [基底の一ハンドルと制限](papers/sections/handle.tex) で、この生成系を二枚の補集合と巡回被覆へ持ち上げ、解消の押し出しの核を幾何的に実現する。次数 5、旗、次数 8 では被覆前の全ての例外曲線について $\mathcal O_C(-1)$ を実現する。

$h\ge2$ なら **9 型の全て** で、[隣り合う二枚を結ぶ球面](papers/sections/pairkernel.tex) $N(h-1)$ 個が固有対象を厚く生成する証明案を得た。$N=-\chi(X)$ である。[固有対象の代数的 K 理論](papers/sections/propkt.tex) は各成分と節点の剰余体から決まる。三重積と次数 7 の場合、複素係数では全ての三球面を使っても直和因子を取る操作が要る。二節点が係数体上共役なら [三角生成](papers/sections/triangles.tex) が可能になる。

[三次ホモロジーでの計算](papers/sections/sphclasses.tex) と [二枚の補集合での切れ目](papers/sections/slits.tex) では、閉完全ラグランジュ三球面の基本類が張る整数の部分群を記述した。元の $X$ では次数 1〜5 で全体、旗で巻数とのキャップ積の核、三重積・次数 7・次数 8 で零である。巻数による $h\ge2$ の被覆では最後の三型に指数二の条件が現れる。[残りの有限被覆](papers/sections/extraspheres.tex) では次数 8 の捩れにより切れ目で消滅類が交換される。

次数 5 と旗多様体では [一つの三球面の基本類の判定](papers/sections/weightspheres.tex) も得た。二枚を一枚ずつ戻した像を、根格子の双対の符号付き座標に限る。像の対はそれぞれ 50 組、18 組で、巻数のキャップ積が零のもとで、各組の上には交線の二重法円束で移った階数二の格子全体が現れる。

[正則ファイバーの固有対象](papers/sections/surfacecompact.tex) を、消滅二球面と二トーラス上の階数一局所系で厚く生成する証明案を得た。次数 6 では旗と積の両方の消滅球面を用いる。トーラスの基本類は楕円曲線の $H_1$ の原始元をちょうど取り、生成に必要十分なのは有理数上で二方向を張ることである。[正則円環での積](papers/sections/annulargen.tex) を両端で取ると、二枚の補集合と巻数による被覆で、中心の原点を除く全閉点上の固有対象を厚く生成する。

[円環の関手を固定する自己同値](papers/sections/turnflop.tex) を一枚の圏の自己同値から復元し、円板の回転を [フロップと線織面での逆捻りによる全捻り](papers/sections/turnbraid.tex) に同定する。被覆前の次数 5 以上ではこの群は節点ごとの自由アーベル群で、幾何的に実現される部分群は次数 5 と旗で全体、三重積・次数 7・8 で対角部分だけである。

[原点上の生成](papers/sections/origin.tex) では複数の切れ目を使う。切れ目での値を、解消から押し出し楕円曲面まで戻した対象と比較する。さらに[円板の回転](papers/sections/rotation.tex)は停止解除後の次数を二つずらし、押し出しを保つ。被覆前の次数 5〜8 の五型では、[一つの非零対象からの生成](papers/sections/torusgen.tex)により、一つの三トーラスと階数一局所系から回転を使い原点上の全体を得る。これで二枚の補集合と巻数の任意の巡回被覆の**全 9 型**で、複素係数の全固有対象を閉完全次数付きラグランジュと階数一局所系で厚く生成する証明案を得た。

[有限個の三トーラス](papers/sections/torialone.tex) とその上の階数一局所系だけで厚く生成できる。これは全ての連結有限被覆にも移る。さらに[有限被覆での三重積](papers/sections/cuptrace.tex) を使い、二枚の補集合と巻数の巡回被覆では、連結な閉完全整数次数付きラグランジュのある有限被覆から三トーラスへ非零次数の写像があれば、もとの部分多様体自身が三トーラスであるという証明案を得た。Sun の仮想支配により、単体体積は二枚の補集合の任意の連結有限被覆、一枚を戻した空間とその巡回分岐被覆で常に零となる。

被覆を取る前には [次数 5 以上の位相型](papers/sections/universaldisks.tex) を決める証明案を得た。無限基本群なら普遍被覆上の Floer 複体と量子積により円板が検出され、$T^3$ と $S^1\times S^2$ に限られる。有限の場合は次数 5 と旗で $S^3$、次数 8 で $\mathbb R\mathbb P^3$、三重積と次数 7 では存在しない。複素係数で九型の全固有対象を全ての埋め込みと有限階数局所系から三角生成する際、$K_0$ の商は三重積と次数 7 で $\mathbb Z^3$、他で零となる。[二球面と円周の積の円板](papers/sections/rootpot.tex) は次数 5 以上で各非零係数の絶対値が一となる。九型の三次ホモロジーを全ての基本類で割った商は三重積で $\mathbb Z/2$、次数 7 で $\mathbb Z\oplus\mathbb Z/2$、他で零となる。

[閉完全ラグランジュの素分解に関する別稿 v0.1](papers/essential.tex) は群環係数を使う。滑らかな三次元 Calabi–Yau ミラーがアフィン基底上固有な場合、連結な閉完全整数次数付きラグランジュは球面空間形と $S^1\times S^2$ の連結和か、平坦多様体に限るという証明案を得た。九型と比例する追加二型の全連結有限被覆、および可約な切断の 16 組では、各 HMS の証明案を用いると平坦な場合は三トーラスに限る。一枚を戻して分岐させたときは連結和の場合だけが残る。各連結和の存在は主張しない。

二枚の補集合と巻数の巡回被覆では、[三トーラスの基本類](papers/sections/torusclasses.tex) は交線の $H_1$ の原始元に二重の法円束を取ったものに一致する。二つのトーラスの幾何的交点数の下界は、元の二類の交点数の絶対値の 4 倍である。[三トーラスでの三角生成](papers/sections/torustri.tex) では原点上で $K_0$ の階数 2 の直和因子だけが得られる。[原点の外に台を持てる場合](papers/sections/away.tex) は、捩れ Alexander 多項式を使うと、連結な閉完全整数次数付きのものは $T^3$ と $S^1\times S^2$ に限られる。この二種類で原点の外の固有対象を三角生成する。

[原点上の代数的 $K$ 理論](papers/sections/origink.tex) は一枚の固有対象の $K$ 理論と曲線の $G$ 理論の直和になる。$h\ge2$ でシートを巡回的に結ぶ $hN$ 個の三球面は原点上を厚く生成するが、錐だけでは足りない。[三角生成](papers/sections/triangles.tex) には七型で一枚の生成系を加えればよい。残る積型と次数 7 で全ての三球面から三角生成できる条件は、二節点が係数体上で共役なことである。例えば有理数上では三角生成でき、複素数上では $K_0$ の商が $\mathbb Z$ 一つ残る。

## 三次三様体の二つの独立稿

[独立稿 v0.13](papers/cubic-koszul.tex) 第2節は滑らかな有限型アフィン基底上の族による Koszul 双対性を扱う。独立な二点間の射と高次合成から、係数を忘れた完全加群の自己射代数と終点の作用を復元する（定理2.2）。中心上の有限性と滑らかさによる生成判定（補題2.3、定理2.4）、ファイバーの同時固有値による検査（命題2.6）、二つの族の比較（系2.7）を与えた。非零な滑らかな半アフィン圏で、係数を忘れると完全生成元になる固有な加群族の非零ファイバーの台を指定できる必要十分条件は、その閉集合の次元が中心の次元に等しいことである（定理2.9）。台と各点の生成（定理2.10）では特異な基底も許す。一般論は三次型の解析に依存しない。

三次型ではミラー側の二変数族がこの下界を達成する。定理1.2は主稿と停止解除稿を使わずにコンパクトな球面の変形から全 wrapped HMS を導く**追加仮定を置かない証明案**。系1.3は二つの対数 PSS 類を非零定数倍まで同定し、各中心点に寄与する一つのファイバーで生成する。代数側の生成と完備化の障害は命題5.4〜系5.6。定理7.2は一接触、命題9.3は線形模型との比較、定理10.5は固定した重みの代表についての円環の二式を扱い、定理10.2で $D=1$ を導く。仮定6.5を使う経路は別にある。定理2.4と既知の表現可能性の関係、定理10.5の独立検査と公表前の論点は[研究ノート](01_research_notes.md)を参照。外部査読・形式検証は未了。

[停止解除稿 v0.12](papers/cubic-stop.tex) は三次型の別証である。第1節では Hori–Vafa の商の粗空間、標準 Laurent 多項式、Doran–Kostiuk–You の階数二の模型を座標で比較する。定理1.1はポテンシャルを忘れた全空間への整数次数付き wrapped HMS。Fermat 型の $W=(V/U)^3$ を使う。補題2.1で錐状の襟に入る帯の幅を評価し、複数の停止と挿入を一つの Hamilton 同位で運ぶ。補題2.3では商の左随伴の余単位で自然変換を持ち上げ、区間反転のシフトと三挿入の完全三角を求める。補題3.1で継続元を対角行列として持ち上げ、同じ共終列で GPS の二つの普遍模型を比較する。命題3.2は二枚の頁を交換して挿入を因子 $\mathcal A$ への制限として復元し、安定化した頁の正の被覆変換を $\mathcal O_{\mathcal T}(\mathcal A)$ とのテンソルに同定する。ここで補題3.3により単位を固定したモナドの積と高次の整合性を決めてから、因子が被約であることを導く。式 (1.3) で外部停止の解除を開制限に同定する。個別の消滅球面の標識や追加の切断仮定は用いない。主稿との関係、Abouzaid–Sylvan などの先例、証明の点検箇所は[研究ノート](01_research_notes.md)を参照。外部査読・形式検証は未了。

## 可約切断を許すとき

[別稿 v0.3](papers/reducible.tex) は $S+T$ が被約単純正規交叉かつ少なくとも一元が可約の場合を扱う。[成分の組](papers/sections/split.tex) は次数 6〜8 の 16 通りで、8 通りはトーラスまたはトーラスと曲面の積である。さらに 7 通りに対し、[直線に沿う一次式](papers/sections/affine.tex) の近くで [消滅球面の交点と次数](papers/sections/scaling.tex) を計算し、[球面対象の同時標識](papers/sections/compact.tex) と [爆発公式](papers/sections/attach.tex) による証明案を記した。旗多様体で両方が可約な最後の組は正方形の四項式になる。[内周の組紐](papers/sections/square.tex) を線束とのテンソルに同定し、[円環での操作](papers/sections/rotate.tex) から通常二重点の小解消の開部分をミラーとする証明案を記した。全 16 通りから得る同値類は [中心の因子類群を含めて比較](papers/sections/centres.tex) すると 10 個になる。滑らかな二元の 9 個と合わせて 19 個である。これとは独立に [可約な場合の mirror $P=W$](papers/sections/splitpw.tex) も全ての組で計算した。

[有理ホモロジー三球面](papers/sections/splitspheres.tex) は旗の二組に限って存在し、全て三球面になる。基本類は一方だけが可約なら向きを固定して平行な三本の整数直線、両方可約なら一本の整数直線となる。後者では四項式の実球面の周期を積分し、対数の分岐で格子の一歩を得る。

## 再現

リポジトリ直下で実行する。LuaTeX-ja、和文フォント、TikZ、BibTeX と latexmk を含む TeX Live を用いる。LuaHBTeX 1.18.0 と latexmk 4.86 で、全 17 稿を補助ファイルのない状態から組版して確認した。主原稿は次のコマンドで組版できる。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/del-pezzo-threefold-mirror.tex"
```

別稿はファイル名を替える。全稿をまとめて組むときは次の通りである。

```sh
set -e
for paper in papers/*.tex; do
    latexmk -norc -r "$PWD/.latexmkrc" "$PWD/$paper"
done
```

生成される PDF と SyncTeX は `build/` に置き、Git では追跡しない。VS Code では LaTeX Workshop の設定を同梱している。数値表は `python3 checks/numerics.py` で再現できる。ほかの検算を含む実行方法と必要な Python のパッケージは [計算の再現と範囲](checks/README.md) を参照。
