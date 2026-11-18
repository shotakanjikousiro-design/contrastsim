# 同梱データのライセンスと出典 / Asset licences

このフォルダのデータは、以下の素材を改変したものです。再配布・改変時はこの表示とライセンスを保持してください。

## vessels_precise.json（血管ネットワーク）, meshes.npz の心腔メッシュ
- **Z-Anatomy — The libre 3D atlas of anatomy**（Gauthier Kervyn, Marcin Zielinski ほか）
  ライセンス: **CC BY-SA 4.0** — https://creativecommons.org/licenses/by-sa/4.0/
  入手元: https://github.com/Z-Anatomy/The-blend （Z-Anatomy.zip / Startup.blend）
- Z-Anatomy 自体が **BodyParts3D**（© DBCLS, CC BY-SA 2.1 JP）を基にしています。
- 改変内容: 血管カーブ（中心線と半径）の抽出、BodyParts3D 由来の骨格（skeleton.glb）への位置合わせ
  （全体の相似変換 + 骨ごとの剛体補正のブレンド）、一部血管の半径補正、接続・流れの向き・灌流領域の自動付与、
  日本語名の付与。心腔・肺動脈幹メッシュは座標変換のみ。
- Z-Anatomy に含まれる非営利（NC）条件付きの素材（腎臓モデル、内耳モデル）は**使用していません**。
- 改変物のライセンス: **CC BY-SA 4.0**

## skeleton.glb（骨格）, meshes.npz の臓器メッシュ（肝・脾・膵・胃・腎・脳）
- **BodyParts3D, © The Database Center for Life Science (DBCLS)**
  入手時のライセンス: **CC BY-SA 2.1 JP**（https://creativecommons.org/licenses/by-sa/2.1/jp/）
  入手元: https://github.com/Kevin-Mattheus-Moerman/BodyParts3D （Release 3.0 の STL）
  論文: Mitsuhashi N, et al. BodyParts3D: 3D structure database for anatomical concepts. Nucleic Acids Res. 2009;37:D782-5.
- skeleton.glb は BoneSim（骨透かしシミュレーター）の assets/skeleton.glb と同一（向き・縮尺の変更、ポリゴン削減、統合あり）。
- 臓器メッシュ: mm → m の単位変換とポリゴン削減。
- 改変物のライセンス: **CC BY-SA 2.1 JP**（またはそれ以降の同条件の CC ライセンス）

## アドオンのプログラム
- GPL-3.0-or-later（Blender の Python API を使うため）

教育・可視化用です。医療の診断・治療・撮影条件の決定には使用しないでください。
