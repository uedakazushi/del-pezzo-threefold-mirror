# 研究方針

2026-12-30 / v0.130　[運用](AGENTS.md) ・ [主原稿](papers/del-pezzo-threefold-mirror.tex) ・ [ノート](01_research_notes.md)

## 目標と現状

滑らかな del Pezzo 三様体の半反標準系から横断的な滑らかな二元を除く。標準の完全シンプレクティック構造、対数体積形式による整数次数、複素係数で、直和因子完備な wrapped 深谷圏と明示的な代数幾何学的ミラーの完全複体の圏との増強付き同値を目指す。指数 4 の $\mathbb P^3$ を含めて 9 型。次数 1, 2 での「超平面」は偏極の切断である。

[九型の方程式と参照表](README.md#ミラーと主張の範囲) で零ファイバーの選び方を固定する。主原稿の定理 1.2 は、対応する開有理楕円曲面 $f_d:Y_d\to\mathbb A^1$ から $xy=f_d$ のクレパント解消を取るという、全型の **証明案** である。個別の球面の標識を未知の仮定として残していない。外部査読・形式検証と新規性の確定は未了。特異な三様体や非横断的な二元は範囲外とする。

- **構成**　[超平面束の切断](papers/sections/pencil.tex) で円板の例外列と正則な円環を頁に沿って貼る。一臨界点では平行移送した円板を停止付きの余芯として実現する。外部停止は無限遠に置き、残す個数に応じて壁を押す。[二つの停止の交換](papers/sections/bandswap.tex) から随伴比較の標準射を求め、[有限回転](papers/sections/hopf.tex) と安定化を同時に選ぶ。最小模型の平均のほか、[原点を通る直線](papers/sections/orbitstab.tex) を用いれば二停止付き平面で原始形式を保つ離散群と停止解除を任意標数で扱える。頁の同値には Hacking–Keating らの既知の結果を用いる。挿入と零ファイバーの同時同定には、[節点の剛性](papers/sections/nodes.tex)、[二つの対合](papers/sections/degree-four.tex)、[低次数の順序](papers/sections/order.tex) を使い分ける。[逐次爆発](papers/sections/uniform.tex) は代数側の同じ貼り合わせを与える。
- **独立の検査**　定理 1.1 は [シンプレクティックコホモロジー](papers/sections/hochschild.tex) から九型を識別する。中心だけでは足りない。[余鎖の貼り合わせ](papers/sections/centre.tex) と [ミラー側の計算](papers/sections/hodge.tex) では、一次以下の一致と三次で現れる核を調べる。不変量の一致から圏同値は推論しない。
- **応用**　[交点形式](papers/sections/variation.tex)、[一枚を戻す操作](papers/sections/single.tex)、[固有解消](papers/sections/flops.tex)、[対数 PSS 類](papers/sections/normalization.tex) を圏同値と比較する。標数零の係数、巻数の被覆、直和因子を加える前の圏では個別に仮定を確認する。一枚の補集合、二枚の補集合、停止付きの円板を区別する。

## 優先課題

1. **HMS の証明を固める。** [円環の貼り合わせ](01_research_notes.md#円環の貼り合わせと独立検証点) から始め、第 9.2 節の内外の円板を保つ変形、式 (9.2) の包含の同時性、[命題 9.6](papers/sections/bandswap.tex) の原始形式に沿う帯の移送と、[重み付きの頁](01_research_notes.md#重み付きの頁と対角回転) での同変な選択を点検する。[命題 15.4](papers/sections/orbitstab.tex) で、角度順の向き、通常の積との比較を検証する。[命題 15.5](papers/sections/raytransport.tex) は完全項がある場合も、角度を分けた第三の列からの射で関手を比較する。次は混合した帯の同位と、[有限個の対象での比較](01_research_notes.md#円筒化の選択独立性を調べる手順) による適用範囲の拡大を検証する。[頁の判定](01_research_notes.md#頁と三様体での点の判定) では、標識で消える自己同値、作用の整合性、局所系を付けた制限米田加群を検証する。[消滅路の同時標識](01_research_notes.md#消滅路と零ファイバーの成分) によって、零因子の分割ごとに二円板の列を選べる。[外部停止の一周](01_research_notes.md#三次元の平面と二つの生成) から射影的解消の全直線束と最小本数の三角生成を得た。[非射影的な場合](01_research_notes.md#非射影的な解消と平面) の点の判定は三、五節点で可能、二節点では不可能という証明案を得た。次は双対列の向きと台を持つ群での交換を検証する。消滅球面の列に関しては [一臨界点の挿入](papers/sections/transport.tex) の Spin 構造と右随伴、[消滅弧の標識](papers/sections/matching.tex) の向きを照合する。低次数の [標識に依存しない別証](01_research_notes.md#消滅球面の個別の標識を使わない経路) と仮定を混ぜない。
2. **形式変形での HMS を調べる。** [変形稿](papers/deformations.tex) の定理 1.1 は低次数の持ち上げを課した変形を分類し、定理 1.2 はその接空間を定数軌道の像に同定する。定理 1.3 は [二形式による変形](01_research_notes.md#低次数を保つ圏の変形) に形式座標の取り替えを許した各 Artin 商での同値を与える証明案である。定理 1.4 は [トーラスの円板と局所系](papers/sections/dftori.tex) から指数関数で座標を与える。次は [標点の極限](papers/sections/dfincidence.tex) と [二出力の演算](papers/sections/dfvolume.tex) を照合し、[三形式の規格化](papers/sections/dfextension.tex) を変形方向の接続と比較する。
3. **円周作用を幾何側で検査する。** [円周作用稿](papers/cyclic.tex) では、両ミラーの負巡回ホモロジーを全次数で計算し、主稿の HMS のもとで通常と高次の dilation を判定した。[閉弦の移送](papers/sections/cyctransfer.tex) と [体積形式の微分](papers/sections/cycconnection.tex) を使う。定理 1.4 の semi-dilation の判定では、次数 7 に必要な [定数軌道からの写像](01_research_notes.md#商関手の留数と次数七の持ち上げ) を、[交点数の一次変分](papers/sections/cycincidence.tex) によって求めた。定理 1.5 は [周期化の前の格子と余芯の指標](01_research_notes.md#定数軌道と余芯の指標) を記述する。標点付きの領域の向きと、同じ余芯の単位を入れる円板の作用の評価を再検証する。[低次数から一般の指数列への拡張](01_research_notes.md#brieskornpham-型と最小指数) では、指数 2 を許すミラーの適用範囲を確認する。
4. **制限関手と埋め込みを調べる。** [余芯と二つの制限](01_research_notes.md#余芯と二つの制限) では、三様体の HMS によらず全型とその連結有限被覆で三角包の $K_0$ を求め、巻数の被覆で二つの Viterbo 制限を計算した。[制限関手と開集合](01_research_notes.md#制限関手と開集合) では、任意のトーラスで普遍局所系の式を与え、両端の正則円環で開制限を同定した。[反射性と制限米田関手](01_research_notes.md#反射性と制限米田関手) で、一枚を戻す商は解消の核への制限として復元できる。一枚の側の反射性には [Reeb 流の一周](papers/sections/rfaction.tex) による独立の証明案もある。[Viterbo 制限と商](papers/sections/rftransfer.tex) は安定化を同時に選ぶと増強付きで一致する証明案。次は最高作用の比較と曲率、有限の有向圏での円筒化、停止の近くの包含を再検証する。[固有対象の三角生成](01_research_notes.md#高次数の全ての埋め込み) では二つの節点、係数制限と [局所系の階数](papers/sections/kpoints.tex) を検証する。[両端の点](01_research_notes.md#両端の点と一つの同値) と [中間の点](01_research_notes.md#被覆からの帰還と中間の点) の同時実現を全九型の整数段と次数 1〜4 の中央成分の分数段で示す案を得た。[一点の実現条件](01_research_notes.md#一点の表示とチャートの合併) を、[次数 6 以上の四型](01_research_notes.md#次数六以上の交点と指標の族) では非射影的な解消も含めて決定した。[通常二重点での復元](01_research_notes.md#節点ごとの復元と最小交点数) から次数 6 以上の一往復ごとの最小交点数を求めた。次数 5 では、[帯の移送と平滑化](01_research_notes.md#次数五の帯と五つの節点) と [節点の層の比較](papers/sections/thpointeddisk.tex) によって [全巻数被覆で全五節点の実現](papers/sections/thpentcover.tex) を得た。終域を固定して五つの標準チャートの族を全て覆える場合と同値の最小個数を決める案には [有限列挙](checks/pentagon.py) を含む。二つの出口の向きと鎖の判定を重点的に再検証する。次数 1, 2 では [腕を避けるチャート](papers/sections/thtriangles.tex) と [平滑化を保つ回転](papers/sections/thsmoothrotation.tex) を用い、一周の帰還の必要十分条件を得た。[辺長の最大公約数](01_research_notes.md#辺の長さと二因子の割合) により、全成分を同じ割合で分ける全ての場合と、多角形だけを指定した最小周回数を得た。次数 1〜4 の標準の三角形と長方形の一辺の変換では、[二つの円錐曲線束](01_research_notes.md#二つの円錐曲線束による配分) によって成分ごとの配分も得た。[臨界値の各群](01_research_notes.md#臨界値の各群と滑らかな法扇) を区別すると、法扇が滑らかな四角形と [五角形](01_research_notes.md#五角形の三因子と五つの式) 計 89 型の全分解が被覆でも得られる。任意の多角形で [和から元の対を復元できない場合](01_research_notes.md#和だけで区別できない対) を 13 通りに絞り、[二次・三次の座標変換](papers/sections/symmetricconics.tex) を用いて両方の対を得た。次数 6 以上では [軸の平滑化の偏角](papers/sections/thtoricloops.tex) を用いて [全てのトーラスチャート](papers/sections/thhighatlas.tex) で点と二因子を実現する案を得た。[点の層の貼り合わせ](papers/sections/thpointspace.tex) から全九型の固有解消を復元する。次は付着円板の標識と分離性を再検証し、次数 5 で平行な二本の付着への作用を求める。二本の矢と位数 4 の点での特殊化を再検証し、腕に会う点の族を指定した帰還を調べる。
5. **鉛筆の作用を識別する。** [小周回](01_research_notes.md#小周回の球面関手) は軸上の球面関手の捻りであり、[枠付き組紐](01_research_notes.md#枠付き組紐と全回転) では写像類群への単射とホモロジーへの作用の核を求めた。[有限対称性と回転の冪根](01_research_notes.md#有限対称性と回転の冪根) から、低次数の方程式の根の交換へ進む。
6. **独立稿の検証。** 三次型では [二変数族](01_research_notes.md#三次の二変数族) の固定重みの円環の向きと [停止解除](01_research_notes.md#三次の停止解除と二種類の被覆) の挿入の復元を検証し、二つの対数 PSS 類の定数を比較する。他の各稿は [論文別の検証点](01_research_notes.md#論文別の検証点) から必要な項目だけに進む。

## 原稿の分担

| 日本語 LuaLaTeX | 主な対象 |
|---|---|
| [主稿 v0.58](papers/del-pezzo-threefold-mirror.tex) | 九型の HMS、解消、閉弦、切除と被覆 |
| [消滅路 v0.18](papers/thimbles.tex) | 消滅路と零因子の分割、平面による直線束の実現と最小生成系、解消ごとの点の判定、有限回転で戻る二トーラス、辺長と二因子の割合、被覆の各段の三トーラス、次数五以上の一点の実現、次数六以上の全チャート、点の層の貼り合わせ、節点での復元と三トーラスの最小交点数、次数五の頁の自己同値と円板の比較 |
| [変形 v0.3](papers/deformations.tex) | 低次数を保つ変形の普遍族、二形式の重みを入れた余芯の圏の HMS |
| [円周作用 v0.5](papers/cyclic.tex) | 負巡回ホモロジー、dilation、閉弦の移送と定数軌道 |
| [Brieskorn–Pham v0.1](papers/brieskorn.tex) | 行列因子分解による低次数の再計算と全周期の最小指数 |
| [三次の族 v0.13](papers/cubic-koszul.tex) | 族による Koszul 双対性、最小次元と三次の独立な HMS |
| [三次の停止解除 v0.12](papers/cubic-stop.tex) | 二停止の回転、三つの挿入と三次の独立な HMS |
| [可約切断 v0.3](papers/reducible.tex) | 被約単純正規交叉で一方が可約な場合 |
| [反射性 v0.4](papers/reflexivity.tex) | 周期的な接触端、固有対象からの復元と生成の段数、二枚の場合の障害、Viterbo 制限と切断 |
| [閉完全ラグランジュ v0.11](papers/lagrangians.tex) | 係数体、局所系、埋め込みの位相と生成 |
| [素分解 v0.1](papers/essential.tex) | 群環係数と基本群への制約 |
| [鉛筆の作用 v0.5](papers/pencil-actions.tex) | 二端の自由群、小周回の球面関手、枠付き組紐と回転の冪根、同じポテンシャルの三トーラス |
| [組紐 v0.1](papers/braids.tex) | 解消の相対自己同値と台、冪根 |
| [代数的 K 理論 v0.10](papers/k-theory.tex) | 余芯と二つの制限、直和因子、被覆の作用と移送、三角生成の整数障害 |
| [境界 v0.1](papers/boundary.tex) | 無限遠の接触多様体と充填の区別 |
| [境界捻り v0.3](papers/factorizations.tex) | 符号付き長さ、正分解からの充填 |
| [重複ファイバー v0.4](papers/multiple.tex) | 分岐後の二つの圏、平方類と整数 Euler 形式 |

[再現手順](README.md#再現) と [検算範囲](checks/README.md) を参照。一次資料の照合先は各原稿の序論・証明と [文献表](papers/references.bib) に置く。

## 共通原則と保存

数学的価値・新規性・正確性と実現性に従い方針を調整し、現時点の到達点と核心の障害を残す。証明、仮定、予想、計算を区別する。一次資料の版・参照箇所・適用範囲を明記し、訂正は依存する記述にも反映する。現行の日本語 LuaLaTeX 原稿、方針、ノート、再現に必要な入力とコードを保ち、旧版や実況、重複、生成物を含めない。正本はこのリポジトリの main。通常のコミットと push は承諾不要で、長時間なら15〜30分を目安に保存する。反映確認の後に research-hub の該当項目を更新する。並行編集を保ち、force push と Actions は行わない。Library は push 不能時の緊急保存または明示依頼に限る。手順は [README](README.md) と [AGENTS](AGENTS.md) に従う。
