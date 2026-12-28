# del Pezzo 三様体の二超平面補集合の HMS

2026-12-28 / v0.1　研究中

滑らかな複素三様体 $Z$、豊富な $H$、$-K_Z=2H$ と、滑らかで横断的な $S,T\in|H|$ に対し、$Z\setminus(S\cup T)$ の整数次数付き wrapped 深谷圏を調べる。[elliptic-logcy-mirror](https://github.com/uedakazushi/elliptic-logcy/blob/42caae9194fcd123e7f8a6ccd4cbb5dc35594abd/papers/elliptic-logcy-mirror.tex) の拡張である。

- [研究方針と再開点](00_research_plan.md)
- [主原稿](papers/del-pezzo-threefold-mirror.tex) ・ [文献](papers/references.bib)
- [研究ノート](01_research_notes.md)

現時点で、HMS を仮定せず全 9 型を Hochschild コホモロジーから区別する証明を記した。全型の幾何学的 HMS は研究課題である。

## 再現

リポジトリ直下で実行する。LuaTeX-ja、和文フォント、BibTeX と latexmk を含む TeX Live を用いる。VS Code では LaTeX Workshop の設定を同梱した。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/del-pezzo-threefold-mirror.tex"
python3 checks/numerics.py
```

PDF と SyncTeX の出力先は `build/`。数値表の検査は Python 3.8 以降の標準ライブラリのみを使う。スクリプトは有限計算を検査する。圏同値の形式検証は行っていない。
