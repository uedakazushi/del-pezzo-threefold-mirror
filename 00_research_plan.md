# 研究方針

2026-12-29 / v0.22　[運用](AGENTS.md) ・ [主原稿](papers/del-pezzo-threefold-mirror.tex) ・ [ノート](01_research_notes.md)

## 目標と現状

滑らかな del Pezzo 三様体の半反標準系から横断的な滑らかな二元を除く。標準の完全シンプレクティック構造、対数体積形式による整数次数、複素係数で、直和因子完備な wrapped 深谷圏と明示的な代数幾何学的ミラーの完全複体の圏との増強付き同値を目指す。指数 4 の $\mathbb P^3$ を含めて 9 型。次数 1, 2 での「超平面」は偏極の切断である。

[幾何](papers/sections/geometry.tex) と [中心上の加群](papers/sections/hochschild.tex) に、9 型を分離する証明を記した。Picard 数が増えると二つの面をつなぐ線形写像が必要になる。行列を決定しなくても次数・Picard 数・第三 Betti 数は復元できる。全型の HMS について追加の標識仮定を置かない証明案を記した。[高次数](papers/sections/high.tex) は節点の剛性、[次数 4](papers/sections/degree-four.tex) は二重被覆と対合、[次数 1〜3](papers/sections/order.tex) は三本の腕の標識と巡回被覆を使う。[停止付きの同定](papers/sections/hurwitz.tex) は低次数での三次元の商を経ずに、被覆で繰り返された列を重複度の個数の例外対に変異する。[一超平面を戻すとき](papers/sections/single.tex) の Rabinowitz 圏を特異点圏に同定し、固有対象をクレパント解消の押し出しの核とする証明案も得た。さらに [分岐被覆](papers/sections/branched.tex) を含め、ミラーの座標関数の冪による表示と Rabinowitz 圏への制限関手を得た。次数 1〜3 では第四の指数を任意の $l\ge2$ にして [Brieskorn–Pham の表示](papers/sections/pham.tex) に比較した。[導来微分形式](papers/sections/shfill.tex) と [周期軌道の計算](papers/sections/reeb.tex) により分岐次数 $h$ の一超平面補集合で $\mathrm{SH}^*$ を負二次の元上の加群として記述し、$\mathrm{RFH}^j$ は全て $3h+n-3$ 次元となる証明案を得た。$n$ は異なる成分数で、各 $h$ で一超平面補集合は 7 同値類になる。

高次数では、[中心への延長](papers/sections/linear.tex) によって、一意分解整域という仮定から基底の一次性が従う。[一つの球面だけでの検査](papers/sections/transport.tex) で、実次元 2 以上の消滅球面は thimble と挿入の清浄交叉から同定できる。さらに [相対特異点圏](papers/sections/excision.tex) を用い、正則円環を消す商と解消からの押し出しが共通の Rabinowitz 圏への引き戻しと押し出しをともに与える証明案を得た。

次数 1〜3 の [重み付き回転](papers/sections/hopf.tex) と [中間被覆](papers/sections/order.tex) では、停止の挿入と可換な回転を中心の因子の指標と同定した。位数 $e$ の部分群で同変化すると、曲面の基底変換 $w=q^e$ と $xy=q^e$ の解消が得られる。この回転は正則ファイバーに作用し、次の被覆のシートの巡回とは区別する。

二超平面補集合の [巡回被覆](papers/sections/covers.tex) と [中心の一般点](papers/sections/torelli.tex) では全ての連結有限被覆を扱い、標識を忘れた圏の分類と自己同値の中心への作用を求めた。

[全型の解消](papers/sections/uniform.tex) は有理楕円曲面の特定のファイバーを $xy$ で引き戻す。さらに [解消上の微分形式](papers/sections/hodge.tex) から、HMS と独立に中心上の加群を計算した。また、[mirror $P=W$](papers/sections/perverse.tex) と [相対コホモロジー](papers/sections/relative.tex) では全型の Hodge 数、Gysin 写像とモノドロミーを比較した。[ポテンシャル](papers/sections/potential.tex) を閉三様体の量子周期と照合し、[K3 の格子](papers/sections/lattice.tex) を楕円曲面の基底変換から求めた。これらは圏同値の証明案に依存しない。

さらに圏同値を用い、[対数 PSS の二つの元](papers/sections/normalization.tex) を $x,\varepsilon_d y$ と同定する証明案を得た。完全トーラスの局所系から楕円曲線上の点の族を復元して、最高重みで円板ポテンシャルの定数項を比較する。独立に [直線の二点不変量](papers/sections/lines.tex) を使う証明案でも、二つの面を結ぶ $B$ は旗で $-1$、積で $1$、次数 7 で $-10/7$ のスカラー作用となる。さらに [トーラスチャート](papers/sections/toruscharts.tex) の記述により、任意の完全かつ次数付きラグランジュ三トーラスの円板ポテンシャルを既定の模型に代数的変異で移す。ミラーのチャートは広義のものも含めて同変であり、順序を選んだ解消に開埋め込みを持つ。この代数幾何の部分は圏同値によらない。独立検証と新規性確認を残す。

[豊富な二成分が比例する場合](papers/sections/proportional.tex) まで広げ、元の三次型と二次型を被覆を通じて組み込んだ。追加の二型の対数 PSS 元の積は、重複度を入れ $x^p y$ として復元する。全ての連結有限被覆でミラーの広義のチャートの候補を二つの付値で決めた。さらに [幾何的構成](papers/sections/realization.tex) では二次元トーラスの軌道と円板の零極を使い、標準表にある順序付きの分解 53 通りと追加の 6 通りを完全トーラスで実現する証明案を得た。この構成は圏同値の証明案に依存しない。

[完全トーラスの無限列](papers/sections/twisting.tex) では基底の円の捻りの回数を、局所系と一本の弧との Floer コホモロジーで検出する。九型と三次元二次曲面で、二つのポテンシャルは個別に等しく、一方の境界を戻せば Hamilton 同位であっても、補集合内の Hamilton 同位類は異なるという証明案を得た。特異値を囲む円の内外は、捻っても変わらない。

[別稿 v0.2](papers/reducible.tex) では、全境界が被約単純正規交叉で少なくとも一方が可約な場合も扱う。16 通りの成分の組を分類し、8 通りを積に帰着した。さらに 7 通りで正則ファイバーのミラーの負定値曲線に沿う爆発による証明案を記した。旗多様体で両方が可約な場合には、[二根の組紐](papers/sections/square.tex) と [円環の挿入](papers/sections/rotate.tex) により通常二重点の小解消の開部分をミラーとする証明案を得た。全 16 組を [中心](papers/sections/centres.tex) によって 10 同値類に分けた。HMS と独立な [四変数等式](papers/sections/splitpw.tex) も得た。

[三次の独立稿 v0.3](papers/cubic-threefold-mirror.tex) は主稿の降下と独立に、球面の二変数族から全 wrapped HMS を導く。原点の完備化への単射性、対角 Koszul 複体を用いた自己射の復元、全固有台への制限 Yoneda の非充満性を記した。命題6.6では Gao のはめ込みの圏と Jeong–Karabas–Lee の各点の生成定理を使って、二出力演算の収束を経ずに族の射を比較する。定理1.1は仮定6.5の下での帰着である。一接触類の中心への持ち上げは未証明で、Rabah の相対圏の構成には同じ類を持つ因子の本数の条件がある。

[三次の停止解除稿 v0.2](papers/cubic-stop.tex) の定理1.1には、切断を追加仮定にせず、停止付き HMS を経て全 wrapped HMS を導く短い証明案を記した。三次式の斉次性による切断、次数九の曲面 HMS と三重被覆の指標による挿入関手の復元、一回の爆発上の局所化を用いる。主稿と円環の議論を共有する。消滅球面の個別の標識や二変数族の仮定6.5には依存しない。新規性の確認と証明全体の独立検証は未了。

## 優先課題

停止解除稿では、補題2.1の積への変形を主稿の [重み付き回転](papers/sections/hopf.tex) と比較する。特に命題3.2で Giroux–Pardon の命題6.2の証明に加えた、正則な半径に沿って頁を保つ議論を独立検証する。補題3.1の増強付き同変化、命題3.2のモナド、補題4.1のシフトの整合性も点検する。

三次の独立稿では (i) 小さな作用損失の比較をはめ込みの Morse 模型に構成する。補題7.1に続き、勾配線の退化と向きを調べる。(ii) 一接触の標点付き計数（命題6.3）を対数 PSS の閉開像に同定するため、式(7.1)の円筒の端を検証する。[ノート](01_research_notes.md) の三次の節から再開する。主稿と可約境界の別稿では次を優先する。

1. [超平面束の切断](papers/sections/pencil.tex) の円環の次数は停止解除後の非周期性でも確認した。切断の端と降下の関手の自然性を検証する。
2. 低次数では補助束での弧の向き、次数構造と停止解除、二重被覆の作用の同変性を重点的に検証する。
3. [節点](papers/sections/nodes.tex) での商の復元、[増強付きの局所化](papers/sections/linear.tex) の普遍性を点検する。相対特異点圏の表示で、解消からの押し出しの核を実際のコンパクト Lagrange 部分多様体で生成できるか調べる。別々の方法で出た不変量の一致と圏同値の証明を区別する。
4. [重み付きの局所化](papers/sections/weights.tex) と [負二次の作用](papers/sections/shfill.tex) の自然性を検証する。閉弦と圏で次数ごとの次元を別々に計算した。三系列については [他の表示](papers/sections/pham.tex) の指標と照合する。
5. [可約境界の別稿](papers/reducible.tex) では [拡大極限](papers/sections/scaling.tex) の同時比較、[二対の整合性](papers/sections/compact.tex) を点検する。四項式では半回転の中心への作用、円環上の次数と組紐の符号を別の方法でも確認する。
6. [円板と対数 PSS](papers/sections/normalization.tex) の比較では法線の巻数、向きと引き伸ばしの自然性を再検査する。[二つの入力の衝突](papers/sections/lines.tex) での非定数境界軌道を含む面積評価を検証する。標準表示からの完全トーラスの構成では、平滑化と正則性、符号と周期の比較を点検する。全ての曲面チャートでの逆向きの実現と幾何的変異を調べる。無限列では清浄交叉の向き、平行移送による係数、円錐的な弧の扱いを再検査し、特別な局所系のミラーを調べる。

## 共通原則と保存

数学的価値・新規性・正確性と実現性に従い方針を調整し、現時点の到達点と核心の障害を残す。証明、仮定、予想、計算を区別する。一次資料の版・参照箇所・適用範囲を明記し、訂正は依存する記述にも反映する。現行の日本語 LuaLaTeX 原稿、方針、ノート、再現に必要な入力とコードを保ち、旧版や実況、重複、生成物を含めない。正本はこのリポジトリの main。通常のコミットと push は承諾不要で、長時間なら15〜30分を目安に保存する。反映確認の後に research-hub の該当項目を更新する。並行編集を保ち、force push と Actions は行わない。Library は push 不能時の緊急保存または明示依頼に限る。手順は [README](README.md) と [AGENTS](AGENTS.md) に従う。
