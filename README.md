# del Pezzo 三様体の二超平面補集合の HMS

2026-12-29 / v0.74　研究中

滑らかな複素三様体 $Z$、豊富な $H$、$-K_Z=2H$ と、滑らかで横断的な $S,T\in|H|$ に対し、$Z\setminus(S\cup T)$ の整数次数付き wrapped 深谷圏を調べる。[elliptic-logcy-mirror](https://github.com/uedakazushi/elliptic-logcy/blob/42caae9194fcd123e7f8a6ccd4cbb5dc35594abd/papers/elliptic-logcy-mirror.tex) の拡張である。

- [研究方針と再開点](00_research_plan.md)
- [主原稿 v0.42](papers/del-pezzo-threefold-mirror.tex) ・ [文献](papers/references.bib)
- [可約切断の別稿](papers/reducible.tex) ・ [研究ノート](01_research_notes.md)

## 主結果の見方

全 9 型に対し、$I_d$ を無限遠に置いた有理楕円曲面からそのファイバーを除き、$f_d\colon Y_d\to\mathbb A^1$ とする。$d=H^3$ である。[共通のミラー](papers/sections/uniform.tex) は $xy=f_d$ の射影的クレパント解消 $\widetilde W_d$ である。解消は零ファイバーの各成分を重複度の回数だけ順に吹くことで作る。

| $d$ | $1$ | $2$ | $3$ | $4$ | $5$ | $6$（旗） | $6$（積） | $7$ | $8$ |
|---|---|---|---|---|---|---|---|---|---|
| 零ファイバー | $\mathrm{II}^*$ | $\mathrm{III}^*$ | $\mathrm{IV}^*$ | $I_1^*$ | $I_5$ | $I_3$ | $I_2$ | $I_2$ | $I_2$ |

- **圏同値の証明案**　$\operatorname{Perf}\mathcal W(X)\simeq\operatorname{Perf}(\widetilde W_d)$ を目標に、[次数 5〜8](papers/sections/high.tex) で節点の剛性、[次数 4](papers/sections/degree-four.tex) で二つの対合、[次数 1〜3](papers/sections/order.tex) で重み付き超曲面の有限群商を使う。圏の貼り合わせ、完全シンプレクティック構造と標識の独立検証、新規性確認を残す。
- **直和因子を加える前の同値**　[代数的 K 理論稿 v0.5](papers/k-theory.tex) は上の対応の下で $\operatorname{Tw}\mathcal W(X;k)\simeq\operatorname{Perf}(\widetilde W_d)$ を得る証明案。標数零の任意の体で [全連結有限被覆の商スタック表示](papers/sections/kdeck.tex) を与え、[次数 8 の二系列](papers/sections/kextra.tex) も含めて $K_0$ を整数の $H^3$ と同定する。[余芯の持ち上げ](papers/sections/ksheets.tex) を使い、全有限被覆で同時に [引き戻しと移送](papers/sections/kdescent.tex) を保ち、[余芯の写像を実現する比較](papers/sections/kmark.tex) をスペクトルの上で選べる。[ミラーの計算](papers/sections/kblow.tex) と [補集合・被覆のホモトピー型](papers/sections/kcoch.tex) は HMS を仮定しない。
- **固有対象の包含**　[閉埋め込みの基本類と Euler 数](papers/sections/keuler.tex) から、三重積と次数 7 では複素係数で巻数の全被覆について、全ての閉完全次数付きラグランジュと有限階数局所系から固有対象を生成するには直和因子が必要だと分かる。[交点形式](papers/sections/kpair.tex) でその偶奇の障害が wrapped 圏の $K_0$ に残るのは偶数次のときである。[次数 8 の別系列](papers/sections/kaxes.tex) では、同じホモトピー型でも三次交点形式の階数が異なる例を得る。いずれも上の対応に基づく証明案である。
- **接触境界と充填**　[境界稿 v0.1](papers/boundary.tex) は [境界のモノドロミー](papers/sections/bdmon.tex)、[有限位数の回転](papers/sections/bdfinite.tex) から交点形式の余核を HMS と独立に計算する。比例型を含む 11 型の全連結有限被覆について、境界の整数ホモロジーと三重カップ積の符号数の絶対値で接触境界を分類する。[次数 6 の二型](papers/sections/bdcontact.tex) では同じ巻数の被覆の境界が接触同型になる。充填の Euler 標数も加えると [開多様体の固有ホモトピー型と整数次数付き Liouville 変形型](papers/sections/bdclass.tex) が決まる。主稿の証明案を用いると圏同値類の分類と一致する。
- **正分解の長さ**　[境界捻り稿 v0.3](papers/factorizations.tex) では [二本の擬正則球面と反標準曲線との交点](papers/sections/faclines.tex) を追い、[評価差の次数](papers/sections/facarea.tex) を衝突の個数と根系の反射の両方で計算する。境界のファイバー捻りの $h$ 乗の正分解の長さは、次数 1〜5 で順に $60h,36h,24h,16h,10h$、次数 6 で $4h,4h+2,\ldots,6h$、次数 7 と 8 で $4h$ に限られる。消滅格子と球面類も HMS に依存しない証明案を得た。次数 6 の実現は Oba による。[輪を開いた被覆](papers/sections/faccover.tex) と [同変な微分](papers/sections/factrace.tex) から $I_n$ の球面捻りの符号付き長さを求め、[高次数でミラーによる別証](papers/sections/facsymp.tex) を与える。
- **正分解からの充填**　[二成分の輪の正分解](papers/sections/facfree.tex) では球面対象の列が Hurwitz 移動で標準列となる。[挿入関手の同定](papers/sections/facdisc.tex) を用いると、[次数 6 の混合した充填](papers/sections/facfill.tex) の円環のミラーは $xz=(w-3)^a(w-2)^b$ の解消となる。$a+b=h$ の $h+1$ 組が同じ接触境界を持ち、互いに異なる圏を与える。任意の正分解については [消滅球面の整数格子](papers/sections/facarcs.tex) と [中心・ホモロジー・直和因子完備性](papers/sections/faclocal.tex) を参照。複素係数で一超平面補集合とその巡回分岐被覆は、次数 1〜4 で有限錐までの圏がすでに直和因子完備、次数 5〜8 で完備化により $K_0$ の自由階数が一増えるという証明案である。
- **超平面束の切断**　[切断帯からの包含と挿入](papers/sections/pencil.tex) を同じ関手に移し、円環と円板を貼る。図 1 に基づいて例外列の順を指定する。[一臨界点の計算](papers/sections/transport.tex) では図 2 の清浄交叉と円板から来るスピンにより、消滅円を含めて挿入の右随伴を決定する。正の法円を先に置くと、[円板の Euler 形式](papers/sections/variation.tex) は巻数 $h$ の被覆で交線の交点形式の $-h$ 倍である。交線の一次格子は、ミラー楕円曲線の階数と次数の格子に行列式 $-1$ で移る。
- **解消の選択**　[固有クレパント解消の分類](papers/sections/flops.tex) は、各交点で成分の重複度だけの二列を併合する。全交点で一つの全順序を使える場合が射影的な解消であり、この九型では Kähler 性とも同値になる。各交点でのフロップで同値を移すことにより、非射影的な解消にも HMS と切除の図式を拡張する。[トーラスチャートの同時実現](papers/sections/chartflops.tex) は列の先頭に現れる記号で判定できる。
- **中心からの復元**　[球面関手のモナド](papers/sections/cartier.tex) で現れる関数 $f$ について、[零切断で消える作用](papers/sections/linear.tex) を円板側に延長する。中心が一意分解整域なら $f$ は一次式となる。ここでは射の有限生成性は要らない。さらに [Hochschild コチェインの正方形](papers/sections/centre.tex) により、中心が正規かどうかにかかわらず中心全体が $zv=f(w)$ の関数環となることを示す。解消前の空間への制限は 0、1 次で同型、2 次で単射である。[三次での消滅球面のトレース](papers/sections/hodge.tex) の余核には、一枚を戻した三様体の $H^3$ が現れる。
- **境界からの復元**　[一周の移送と挿入の Euler 形式](papers/sections/variation.tex) からも一次性を得る。全型で [消滅格子](papers/sections/vanlattice.tex) を $G_0(F_d)$ に同定し、消滅球面の生成する部分圏を求めた。三つの単純楕円型では Keating の式 (7.6) の直和因子完備化後の同値を与える証明案である。[分岐後の三次交点形式](papers/sections/fieldk.tex) の余核は完備化前の特異点圏の $K_0$ となる。
- **次数 1〜3 の別証案**　[頁の芯](papers/sections/rootdisk.tex) を三つの有限集合の結合に同定する。挿入を決めるには、両端の圏のほかに球面性、像による厚い生成、余捻りの $m$ 乗の自明性だけで足りる。[余捻りからの自然変換](papers/sections/unfold.tex) が $q^m=w$ を与える。[完備局所環上での楕円曲線](papers/sections/goodmodel.tex) の復元と [一般点の同値の延長](papers/sections/diskglue.tex) により、個々の球面の標識と三様体の中心の計算を経ずに挿入を復元する。
- **重み付き回転**　[接触球面の頁と三つの挿入](papers/sections/hopf.tex) を比較し、[回転と同変圏](papers/sections/order.tex) を指標で記述した。次数 1〜3 で重み付き回転の位数はそれぞれ 6、4、3 である。位数 $e$ の部分群で同変化した二超平面補集合の圏には、曲面の基底変換 $w=q^e$ と三様体 $xy=q^e$ の解消を用いる。
- **停止付きの同定**　[鎖の変異](papers/sections/hurwitz.tex) を用いると、各成分の重複度が例外対の個数として現れる。全臨界値を含む円板と挿入を逐次爆発によって同定する第二の証明案である。[一超平面補集合](papers/sections/single.tex) の Rabinowitz 深谷圏は零ファイバーの特異点圏に対応する。
- **二枚と一枚の関手**　[解消の相対特異点圏](papers/sections/excision.tex) を使い、一枚を戻す商と Rabinowitz 圏への標準関手を一つの引き戻し図に記述する。解消からの押し出しで消える部分が、一枚を戻した圏の固有対象に対応する。全 9 型と任意の巡回分岐次数が対象である。
- **分岐と零因子**　[一枚を戻す操作](papers/sections/branched.tex) と戻す切断に沿う $h$ 重巡回分岐被覆に対して、ミラーの $x^h=0$ の $\mathbb G_m$ 同変特異点圏を用いる。[重みごとの射の比較](papers/sections/weights.tex) から $y\ne0$ への制限が Rabinowitz 圏への標準関手になる。次数 1〜3 では [Brieskorn–Pham 型の別表示](papers/sections/pham.tex) とも比較した。
- **一枚を戻した後の分類（複素係数）**　[負二次の元の作用](papers/sections/shfill.tex) と [境界の周期軌道](papers/sections/reeb.tex) により、分岐後の Rabinowitz Floer 群の次元は全次数で $3h+n-3$ と得られる。wrapped 圏では各 $h$ で 7 同値類が残る。$I_2$ を持つ 3 型は第二 Betti 数が異なるが同値になる。
- **係数体と直和因子**　[曲面の標識](papers/sections/rational.tex) と [節点の剰余体](papers/sections/fielddisk.tex) を用い、二枚と一枚の同値を有理数上で構成する証明案を得た。一枚を戻した後、任意の分岐次数 $h$ で同値類は有理数体上で 9、実数体上で 8、複素数体上で 7 となる。[Grothendieck 群](papers/sections/fieldk.tex) の行列式が節点の交換を検出する。代数閉体上で Rabinowitz 圏の $K_0$ の捩れは $(\mathbb Z/h\mathbb Z)^2$ である。
- **重複ファイバーの平方類**　[重複ファイバー稿 v0.4](papers/multiple.tex) は、標数零の任意の体で、二節点の置換と成分の線束の平方根の置換を使い、一枚を戻した後の wrapped 圏と Rabinowitz 圏の完全包を全分岐次数で分類する証明案である。$h\ge3$ では両者が一致することが必要十分である。$h=2$ で二節点が分裂するときは、[片側のシフト](papers/sections/mulglue.tex) で二つ目の平方類の符号を変更できる。$\mathbb Q(\sqrt{-3})$ 上では $h=1,2$ で 8 類、$h\ge3$ で 9 類となる。$\mathbb Q(\sqrt{-15})$ 上では $h=1$ で 8 類、$h\ge2$ で 9 類に分かれる。
- **直和因子を加える前の圏**　[停止解除と開制限](papers/sections/multw.tex) を三角圏の段階で比較した。[同値類の表](papers/sections/multri.tex) では $h=2$ の符号の例外が消え、$\mathbb Q(\sqrt{-3})$ で 9 類になる。余芯の群は $H^3$ に同型で、[固有対象との Euler 形式](papers/sections/muldual.tex) は完全包で行列式の絶対値が二節点が共役なら 2、他は 1 となる。
- **被覆への拡張**　[単元の根と巻数](papers/sections/covers.tex) では $t=s^h$ に対して $xy=f_d^h$ の解消を取り、次数 8 の基本群の捩れから来る被覆も扱う。[中心の一般点](papers/sections/torelli.tex) の楕円曲線と二つの付値によって、連結有限被覆を含めた圏の同値類と自己同値の中心への像を記述した。
- **圏同値を前提にしない計算**　[A 側](papers/sections/hochschild.tex) で次数環から全 9 型を区別する証明を記した。[B 側](papers/sections/hodge.tex) では解消上の微分形式から同じ階数と捩れを検査する。零ファイバーの成分数を $n$、重複度の和を $b$ とすると、原点上の有限長部分の次元は $2(b-n)=b_3(Z)$ である。
- **通常のコホモロジー**　[mirror $P=W$ の四変数等式](papers/sections/perverse.tex) と、[Gysin 写像とモノドロミーの比較](papers/sections/relative.tex) を全型で示した。閉三様体の HMS は含まない。
- **閉三様体との比較**　[二座標の和と量子周期](papers/sections/potential.tex) では同じミラーを既存の Laurent 多項式と比較する。[K3 ファイバー](papers/sections/lattice.tex) では楕円曲面の二重被覆により、Picard 格子とモノドロミーの固定格子の違いを求めた。
- **二つの生成元の同定**　[対数 PSS と完全トーラス](papers/sections/normalization.tex) で、各面の単位元の像を $x,\varepsilon_d y$ に合わせる証明案を記した。$\varepsilon_d$ は次数 4 以下で $1$、それ以外で $-1$。完全かつ次数付きの任意の三トーラスの円板ポテンシャルを、対数体積形式を符号まで保つ双有理変換によって上の Laurent 多項式に移す。原始部分に対する積の作用を [直線の二点不変量](papers/sections/lines.tex) からも直接求めた。
- **トーラスチャートの分類**　[ミラーのチャート](papers/sections/toruscharts.tex) は有理楕円曲面の開トーラスと Laurent 多項式の分解で記述できる。変異での連結性と双対多面体の格子点数を得た。圏同値と円板の比較を使うと、上記トーラスのポテンシャルも同じ変異類に属し、その非零項の指数は一次ホモロジー全体を生成する。次数 8 では、この二切断で得るチャートに現れないトーリック特殊化もある。

- **元の三次型との関係**　[比例する二成分](papers/sections/proportional.tex) まで広げると $\mathbb P^3$ の三次曲面と平面、三次元二次曲面の二次切断と超平面が加わる。連結有限被覆も含めて分類し、ミラーのチャートを二つの付値で記述した。二次曲面二枚では完全かつ次数付きにならない Pascaleff–Tonkonog のトーラスは三次曲面と平面では実現できる。
- **完全トーラスの構成**　[成分の選択と円板](papers/sections/realization.tex) で、標準の Laurent 多項式の順序付き分解を九型で計 53 通り、追加の二型で計 6 通り実現する証明案を記した。特異値の内外の選択、最大値原理、量子周期を用いる。HMS の証明案には依存しない。この数は同位類の数を表さない。

- **同じポテンシャルを持つ無限列**　[基底の円の捻り](papers/sections/twisting.tex) で、九型と三次元二次曲面のそれぞれに、二つのポテンシャルがともに同じ完全トーラスの列を構成した。補集合内ではラグランジュ同位、一成分を戻すと Hamilton 同位である。補集合の圏で局所系の族を比較し、弧の上の対象との Floer 階数 $4(2n+1)$ から補集合内の Hamilton 同位類を区別する証明案を与えた。HMS の証明案を使わない。

## 解消の自己同値と正則円環

[組紐と相対自己同値の別稿 v0.1](papers/braids.tex) は、任意の滑らかな準射影曲面上で零因子の被約台が連結な単純正規交叉である $xy=g$ を扱う。[横断面での復元](papers/sections/liftbraid.tex) と [貼り合わせ](papers/sections/globalbraid.tex) により、特異模型からの引き戻しとその上での台を保つ同値を、交点と成分に付けた組紐で分類する証明を記した。交点で他の色を消すと成分の組紐が残る。重複成分が $(-2)$ 曲線なら [台を仮定しない群の中心](papers/sections/centerbraid.tex) も計算できる。

[9 型での応用](papers/sections/mirrorbraid.tex) は主稿と閉完全ラグランジュ稿の対応に基づく。次数 1〜4 または被覆次数 $h\ge2$ なら、正則円環からの関手を保つ群の中心は円板の回転が生成する無限巡回群である。台を保つ部分群で回転の $q$ 乗根（$q\ge2$）が存在するのは $q\mid h$ のときと、次数 1〜4 で $q=2$ のときに限る。圏の冪根の幾何的実現は別問題である。

## 閉完全ラグランジュと係数体

[別稿 v0.11](papers/lagrangians.tex) は一枚を戻した $X_1=Z\setminus T$ を扱う。次数 6 の三重積、次数 7、次数 8 は複素係数の完全包が同値である。一方 [節点への半線形作用](papers/sections/galois.tex) を追うと、有理数係数の $\mathrm{SH}^0$ は順に $\mathbb Q(\sqrt{-3}),\mathbb Q(\sqrt5),\mathbb Q^2$ と得られる。従って有理数係数では 9 型を区別できる。[Viterbo 制限と向き二重被覆](papers/sections/augmentation.tex) を用いると、初めの二型には閉完全ラグランジュ部分多様体が存在しない。二枚の補集合にもラグランジュ有理ホモロジー三球面はない。次数 5 と旗多様体では、一枚の補集合の閉完全次数付きのものは連結なら $S^3$ に限る。[局所系と正標数の検査](papers/sections/closedlag.tex) を用いる。これらは主稿の高次数の計算に基づく証明案である。

これら二つの非存在例を除く 7 型に対し、[斉次な方程式のモノドロミー](papers/sections/compgen.tex) と [消滅球面の構成](papers/sections/spheres.tex) から、一枚の補集合と任意の巡回分岐被覆の固有対象を、実際の閉完全ラグランジュと局所系で厚く生成する。生成の証明案は代数的ミラーの同定に依存しない。さらに [基底の一ハンドルと制限](papers/sections/handle.tex) で、この生成系を二枚の補集合と巡回被覆へ持ち上げ、解消の押し出しの核を幾何的に実現する。次数 5、旗、次数 8 では被覆前の全ての例外曲線について $\mathcal O_C(-1)$ を実現する。

$h\ge2$ なら **9 型の全て** で、[隣り合う二枚を結ぶ球面](papers/sections/pairkernel.tex) $N(h-1)$ 個が固有対象を厚く生成する証明案を得た。$N=-\chi(X)$ である。[固有対象の代数的 K 理論](papers/sections/propkt.tex) は各成分と節点の剰余体から決まる。三重積と次数 7 では全ての三球面を使っても直和因子を取る操作が要る。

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

リポジトリ直下で実行する。LuaTeX-ja、和文フォント、TikZ、BibTeX と latexmk を含む TeX Live を用いる。VS Code では LaTeX Workshop の設定を同梱した。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/del-pezzo-threefold-mirror.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/reducible.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/lagrangians.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/essential.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/braids.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/k-theory.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/boundary.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/factorizations.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/multiple.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/cubic-koszul.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/cubic-stop.tex"
python3 checks/numerics.py
python3 checks/pencils.py
python3 checks/order.py
python3 checks/fibres.py
python3 checks/periods.py
python3 checks/lattices.py
python3 checks/hurwitz.py
python3 checks/covers.py
python3 checks/reducible.py
python3 checks/weights.py
python3 checks/fill.py
python3 checks/lines.py
python3 checks/cubic_family.py
python3 checks/charts.py
python3 checks/realization.py
python3 checks/cubic_stop.py
python3 checks/flops.py
python3 checks/braids.py
python3 checks/ktheory.py
python3 checks/boundary.py
python3 checks/factorizations.py
```

PDF と SyncTeX の出力先は `build/`。数値表の検査は Python 3.8 以降の標準ライブラリのみを使う。二つ目の検査は SymPy（1.14.0 で確認）を用い、楕円曲面の判別式と Kodaira–Spencer 写像の分子、三つの $I_2$ の節点の方程式と横断性、平滑化係数の積と二重のときの変数変換、$j^{-1}$ の先頭係数を計算する。さらに重複ファイバー稿第10節の垂直線束の関係、反転と回転、多重次数の整数基本因子を $4,8,16,32,64,128$ 角形で検査する。三つ目は標準ライブラリで三組の指数について球面捻りの反射行列、積の $K_0$ 上での作用と部分群の固定点の型を検査する。四つ目は SymPy で成分の交点行列、重複度と解消上の制限写像の階数を検査し、最初の計算と照合する。さらに四変数の mirror $P=W$ 等式と相対 Hodge 数を各型で係数ごとに検査する。五つ目は正則化量子周期を三様体では 20 次、曲面では 10 次まで、量子周期の公式と Laurent 多項式の定数項から独立に計算する。六つ目は K3 の格子の階数、判別式と判別形式の比較のほか、全 9 型で $h=1,2,3$ の停止付き円板の Euler 行列、挿入後の二次の形式と三次交点形式の整数基本因子を検査する。トレースの階数と三次の余核は線束の評価と交点行列から検算する。全捻りについては各交差から整数行列を作り、随伴と軸上の交点による式と照合する。さらに重複ファイバー稿第14、15節の共役な二節点で生じる指数二の部分格子、交代形式と整数上の置換の作用を、三重積では分岐次数 12、次数 7 では分岐次数 3 まで検算する。五、六本目も SymPy を用いる。七つ目は SymPy による交点行列を使い、次数 1〜4 の例外列と鎖の変異で、局所操作、線束の次数、重複度と数値的な作用を検査する。八つ目は SymPy を用いて被覆の指標格子と付値の表を $1\le h\le64$ で検査し、次数 5〜8 の楕円曲線の極と拡大縮小の位数を検算する。九つ目は SymPy で可約境界の対数 Chern 数、単元の階数、三重被覆の分岐、根の条件、正方形での数値作用と判別式、中心の類群と mirror $P=W$、四点のメリディアンと実球面の周期の 24 項を検算する。十本目は標準ライブラリで指標の窓と第四の指数に対する群の重みを 96 まで検算し、重み付きの三つの頁の臨界点、回転のトレースと指標の核、三次の頁の芯の有理係数境界行列、二つの被覆の指標、粗商の不変単項式を調べる。停止解除稿の補題3.1では、始点と長さ 0〜7 の次数列の計 9840 組について、各段のシートの一意性、中性な列の対角性、全シートの同時移動と逆指標を検算する。継続元自体の同定は本文の証明による。十一本目は SymPy を用い、9 型で分岐次数 64 までの導来外冪の次元、周期軌道と局所化の数値、低次数の Milnor ファイバーのモノドロミー、7 型の補助束の臨界点数と Euler 数の関係、節点の次数による整数行列とシートごとの差の格子、原点上の階数と一周の両端での旗の値、符号を除いた重みの軌道の長さと二つの反射の積を検査する。さらに特異な楕円ファイバーでの二元の格子、Jordan ブロックの大きさ 7、局所系の長さ 4 までの巻数による作用を検査する。十二本目は SymPy を用い、次数 6, 7 の直線の二点不変量と楕円曲面上の Kodaira–Spencer 写像の零点から中心の作用を照合する。さらに五型の量子積の関係式から半反標準類の作用の行列式、旗での標数二の一次変形、曲面の根の張る格子と二端からの整数基本因子を検算する。十三本目は SymPy で三次の81指標、同時固有空間の組、Koszul 微分の二乗と二方向の一次変形のホモトピーを検算し、有理数で30種類の作用差と挿入の評価を確認する。混合演算の費用の標本、シートの指標による共役と各指数40までの巻数零の閉路に加え、三根の27通りの割当てと三頂点の一意性、円環の分裂時の費用の標本も検算する。さらに添字区間 $[-4,4]$ の全 6912 通りの分割と打切り、二本のバーで左右独立の 6400 通りの切断、根の泡の座標変換の行列式、外周分裂・薄い端・二つの出力の符号指数を有限範囲で検算する。内周の挿入を三列に切る場合は、領域と入力の置換および演算の指数を 2048 組で照合する。転置多項式の変数変換と、両軸・原点・両座標非零の代表で長さ九の係数環の乗法も調べる。行列式直線の向きの同定や解析的な貼り合わせを判定する計算ではない。十四本目は SymPy を用いて切断の高さの補正項、双対の 16 倍までの格子点数、固定したトーラス表示での順序付き因数分解と指数格子を検査する。十五本目は SymPy を用い、11 型での円板の零極の割り当て、順序付きの分解、冪の定数項と、被覆次数 64 までの付値条件、共通零点と 256 回転までの交叉順を検査する。十六本目は SymPy で停止解除稿の補題2.1の半平面の流れ、相対 Moser 場、端の交換子、幅の微分方程式、動く埋め込みの Hamiltonian と斉次な持ち上げの符号、補題2.3の扇形の原始形式と標識、反転とシフトの式、命題3.2の襟座標、二頁の偏角差と回転の二乗位相を検算する。一点を係数とする矢の圏で、三挿入の全9組の射の次元と余単位の錐も確かめる。流れの完備性、共通幅、圏同値の論証は原稿で行う。十七本目は SymPy を用い、九型の解消数と順序、局所格子と壁を越える式、標準チャート内の因子の交点、被覆次数 10 までの対称鎖分解を検算する。十八本目は同じ交点行列を使って、組紐稿の表 1、953 通りの局所順序で二切片と全捻りの制限、$1\le h\le64$ と $2\le q\le129$ で回転の冪根の数値条件を検算する。十九本目は SymPy で Laurent 多項式から付値と狭義変換の交点数を再構成し、記号の境界の符号、多重次数の全射性、被覆次数 1〜4 の整数基本因子を検算する。次数 8 の追加の二系列では、$1\le h\le24$ で増大イデアルからの整数表現、巻数による拡大類と全部分群のノルム、余不変部分の捩れを検算する。誘導に使う行列式、Milnor 記号の符号と巻数 96 までの切れ目の位置も検査する。$I_2$ の二成分の交点行列と指数二の部分格子では巻数 1〜16、次数 8 の二系列での二軸の商では巻数 1〜8 の整数基本因子を確認する。二十本目は SymPy で境界の法円束の回転と二重被覆変換の行列、二乗根と三乗根の行列例、分類表の一致条件を巻数 64 まで検算する。二十一本目は SymPy で一つの捻りの行列を検査し、$I_2$ から $I_9$、長さ 32 までのサンプルで被覆変換、対数微分の補正、線束による作用を検算する。次数 6 の 2144 組について巻数 64 まで重複度を再構成する。次数 1〜7 で全ての根に対する直線の組と衝突を調べ、9 型で巻数 1〜3 の反射による多角形の面積を検算する。圏同値の形式検証は行っていない。
