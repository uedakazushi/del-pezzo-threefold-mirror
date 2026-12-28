# del Pezzo 三様体の二超平面補集合の HMS

2026-12-28 / v0.3　研究中

滑らかな複素三様体 $Z$、豊富な $H$、$-K_Z=2H$ と、滑らかで横断的な $S,T\in|H|$ に対し、$Z\setminus(S\cup T)$ の整数次数付き wrapped 深谷圏を調べる。[elliptic-logcy-mirror](https://github.com/uedakazushi/elliptic-logcy/blob/42caae9194fcd123e7f8a6ccd4cbb5dc35594abd/papers/elliptic-logcy-mirror.tex) の拡張である。

- [研究方針と再開点](00_research_plan.md)
- [主原稿](papers/del-pezzo-threefold-mirror.tex) ・ [文献](papers/references.bib)
- [研究ノート](01_research_notes.md)

全 9 型を Hochschild コホモロジーから区別する証明を記した。全 9 型について HMS の証明案を記した。[次数 5〜8](papers/sections/high.tex) は小解消、[次数 4](papers/sections/degree-four.tex) は二つの対合の商、[次数 1〜3](papers/sections/order.tex) は重み付き超曲面の有限群商を得る。圏の貼り合わせ、完全シンプレクティック構造と標識の独立検証を残す。

## 再現

リポジトリ直下で実行する。LuaTeX-ja、和文フォント、BibTeX と latexmk を含む TeX Live を用いる。VS Code では LaTeX Workshop の設定を同梱した。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/del-pezzo-threefold-mirror.tex"
python3 checks/numerics.py
python3 checks/pencils.py
python3 checks/order.py
```

PDF と SyncTeX の出力先は `build/`。数値表の検査は Python 3.8 以降の標準ライブラリのみを使う。二つ目の検査は SymPy（1.14.0 で確認）を用い、楕円曲面の判別式と Kodaira–Spencer 写像の分子を計算する。三つ目は標準ライブラリで三組の指数について球面捻りの反射行列を検査する。圏同値の形式検証は行っていない。
