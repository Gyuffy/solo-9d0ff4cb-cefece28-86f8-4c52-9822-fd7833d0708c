# 保种场配种排表 / 转场交接服务 / Conservation-Farm Mating & Herd-Transfer Service

一个精确计算近交系数的配种 API：接收系谱、待核冻精批号和本轮候选公牛名额，
返回每头母牛的配对，以及**整轮预期后代近交系数之和的最坏值**（以最简分数表示）。
同时提供**转场交接 API**：保种场不交出全场系谱，只凭转出牛号生成自包含的 JSON 交接包，
接收场在全新实例上即可查亲缘、补录后代并再次打包转出。

- 近交系数与亲缘系数全程用 `fractions.Fraction` 精确计算，不出现浮点误差。
- 每批冻精只可能来自两头公牛之一；同一批冻精的所有后代一定同父。
- 最多三批待核，各批归属互相独立；枚举全部 `2^k` 种归属并取最坏值。
- 名额不足时返回 `409`（或 `?soft_errors=true` 时返回 `200` + `feasible=false`）。
- 交接包只含本次转出牛的亲缘资料与冻精批号归属；候选公牛按各批**原顺序**记为
  `1`、`2`，其他牛的编号一律不出现（改过号的档案也不例外）。

---

## 1. 遗传学模型

| 量 | 定义 |
| --- | --- |
| 初代（无父母记录） | 互不相关、F = 0 |
| 亲缘系数 `f(a,b)` | 共祖系数，`f(a,a) = (1 + F(a)) / 2` |
| 后代近交系数 | `F(后代) = f(父, 母)` |
| 未知父/母 | 对亲缘系数贡献 0 |

递归式（`z` 为 `a,b` 中在「父母先于子代」排序里靠后的那头，`w` 为另一头）：

```
f(a,b) = ( f(sire(z), w) + f(dam(z), w) ) / 2
```

实现位于 `app/pedigree.py`，用显式栈迭代计算，避免深系谱触发递归上限；
`tests/reference.py` 里另有一份基于加性关系矩阵 A 的独立实现，
`tests/test_kinship_reference.py` 用随机系谱逐对交叉验证二者一致。

**待核批号**在系谱里直接当作父号书写，例如 `sires["D1"] = "X"`，
同时在 `batches` 里声明 `X` 的两个候选公牛。归属确定后放进 `resolutions`
（或调用 `/plan/resolved` 的 `resolution` 字段），该批就退化成普通父号。

## 2. 配种优化目标

育种员给出至多 6 头母牛、至多 3 头候选公牛及各自本轮可配头数。
在所有满足名额的配对表 `T` 中，选择使**最坏归属下整轮总和**最小的一张：

```
min over T   max over 归属 A   Σ_{dam ∈ T}  F(dam, T(dam) | A)
```

- 一张表对**所有**冻精归属都适用（"每种冻精归属都按同一张表配种"），
  所以每张表按每种归属各得一个总和，取其中最大值作为该表的最坏值。
- 名额可行性与归属无关，因此"名额不足"只取决于容量之和与待配母牛数。
- 多张表最坏值相同时，按请求顺序（母牛顺序、公牛顺序）取字典序最小的表，结果确定可复现。

## 3. 已实施的配对

`committed`（或 `/plan/resolved` 的 `committed`）列出**已经配过**的母子对：

- 保持原配对，不允许被重新安排；
- 继续占用该公牛的名额；
- 其预期后代近交系数继续计入整轮总和；
- 其余母牛按当前（可能已更新的）系谱重新择优配对。

`committed` 里的母牛如果在 `dams` 列表之外，会自动补进本轮。

## 4. 运行

### Docker Compose（推荐）

```bash
docker compose up --build        # 默认 http://localhost:8000
MATING_API_PORT=9000 docker compose up --build
```

### 本地

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements-dev.txt
uvicorn app.main:app --port 8000
pytest -q
```

OpenAPI 文档：`/docs`，`/openapi.json`；健康检查：`/health`。

## 5. 接口

两种 JSON 形状等价，字段名接受常见别名（见 `app/schemas.py`）：

### `POST /plan`

```json
{
  "pedigree": {
    "sires": {"D1": "X", "D2": "B2"},
    "dams":  {"D1": "M1", "D2": "M2"},
    "batches": [{"name": "X", "candidates": ["B1", "B2"]}],
    "resolutions": {}
  },
  "dams": ["D1", "D2", "D3"],
  "bulls": [{"id": "B1", "capacity": 2}, {"id": "B2", "capacity": 1}],
  "committed": []
}
```

响应：

```json
{
  "feasible": true,
  "pairings": [
    {"dam": "D1", "bull": "B2", "expected_inbreeding": {"numerator": 0, "denominator": 1, "fraction": "0", "decimal": "0"}, "...": "..."},
    {"dam": "D2", "bull": "B1", "...": "..."},
    {"dam": "D3", "bull": "B1", "...": "..."}
  ],
  "mating_table": {"D1": "B2", "D2": "B1", "D3": "B1"},
  "worst_case_total": "1/4",
  "worst_case_total_fraction": "1/4",
  "worst_case_total_decimal": "0.25",
  "worst_case_total_parts": {"numerator": 1, "denominator": 4, "fraction": "1/4", "decimal": "0.25"},
  "expected_inbreeding_sum": "1/4",
  "worst_case_resolution": {"X": "B2"},
  "attribution_totals": [
    {"resolution": {"X": "B1"}, "total": "0", "total_decimal": "0"},
    {"resolution": {"X": "B2"}, "total": "1/4", "total_decimal": "0.25"}
  ],
  "committed": []
}
```

- `worst_case_total`：整轮预期后代近交系数之和的最坏值，最简分数。
- `worst_case_resolution`：达到该最坏值的冻精归属。
- `attribution_totals`：每种归属下这张表的总和。
- `pairings[].expected_inbreeding`：该配对在最坏归属下的后代 F，
  并给出所有归属下的最小/最大值。

### `POST /plan/resolved`

请求体与 `/plan` 相同，另可带 `resolution`（本批新查明的归属），
用于"查明某批父牛后重排原表"：

```json
{
  "pedigree": { "...": "..." },
  "dams": ["D1", "D2", "D3"],
  "bulls": [{"id": "B1", "capacity": 2}, {"id": "B2", "capacity": 1}],
  "committed": [{"dam": "D1", "bull": "B2"}],
  "resolution": {"X": "B1"}
}
```

### 状态码

| 状态码 | 含义 |
| --- | --- |
| 200 | 排表成功（`soft_errors=true` 时名额不足也返回 200 + `feasible=false`） |
| 409 | 名额不足，无法配齐 |
| 422 | 输入不合法（超过 6 母牛 / 3 公牛 / 3 批、批号未知、归属不是候选公牛、重复项等） |

兼容入口：`/mate`、`/plan/resolve`，以及前缀 `/api`、`/mating` 下的同名路由。

## 6. 转场交接 API

转出方不能提供全场系谱；接收方若只录牛号，系统就会把转入牛当成互不相关的初代。
转场 API 用现有 `Pedigree` 和转出牛号生成一份**自包含 JSON 交接包**，接收场只凭这
一份包就能在全新实例上查任意两头牛的亲缘，或从转入牛与后代中任选几头再次打包。

### 隐私与保真规则

- 交接包是转出牛在父母图上的**祖先闭包**：只保留计算亲缘必需的祖先。
- 只有本次转出的牛保留原编号；其余必须出现的牛（如两条血缘共享的祖先）一律改名为
  不透明占位号 `__ancestor_N`，因此**任何其他牛的编号都不会离场**，包括后来改过号的
  档案——旧号同样不出现。占位号逐包重新生成，且会避开所有真实编号。
- 只有在包内实际作为父号出现的冻精批号才会带出。批号标签保留（接收方按批号上报
  查明结果），但两头候选公牛不写真实牛号，而是按该批**候选公牛的原顺序**记为
  `ordinal: 1`、`ordinal: 2`。候选公牛本身若属于转出材料，它同时是包内普通牛并保留
  自己的候选位置。
- 因为带的是完整祖先闭包，接收场重建出的亲缘系数与保留完整系谱时**逐组合完全一致**；
  即使只把后代再转下一家，下一家查到的组合与系数也不变。
- 同批后代同父；会让牛成为自己祖先的归属组合在枚举时直接剔除。

### 交接包形状

```json
{
  "kind": "conservation-herd-transfer",
  "version": 1,
  "exported": ["G", "D2"],
  "animals": [
    {"id": "D2", "sire": "__ancestor_2", "dam": "__ancestor_6"},
    {"id": "G", "sire": "__ancestor_4", "dam": "__ancestor_7"},
    {"id": "__ancestor_1", "sire": null, "dam": null}
  ],
  "batches": [
    {
      "name": "X",
      "candidates": [
        {"ordinal": 1, "animal": "__ancestor_1"},
        {"ordinal": 2, "animal": "__ancestor_2"}
      ],
      "resolution": null
    }
  ]
}
```

### `POST /transfer/export`

转出场用全场系谱和转出牛号切出交接包。请求体与 `/plan` 一样支持嵌套 `pedigree`
或扁平字段；转出列表字段名为 `animals`，也接受 `transferred`、`exported`、
`selected`、`ids`。

```json
{
  "pedigree": {
    "sires": {"D1": "X", "G": "D1"},
    "dams": {"D1": "M1", "G": "M3"},
    "batches": [{"name": "X", "candidates": ["B1", "B2"]}]
  },
  "animals": ["G"]
}
```

### `POST /transfer/kinship`

接收场在全新实例上凭一份包查亲缘。列出**每种可行的批号归属组合**以及该组合下每个
牛对的亲缘系数，系数为最简分数（同时给出分子/分母）。归属里只出现仍未查明的批号，
值为候选序号 `1`/`2`；全部查明后组合为空对象 `{}`，只剩一种情形。

```json
{
  "package": { "...": "..." },
  "pairs": [["G", "D2"], ["G", "G"]],
  "additions": [
    {"id": "H", "sire": "G", "dam": "D2"},
    {"id": "J", "sire": "H", "dam": "G"}
  ],
  "reports": [{"batch": "X", "ordinal": 2}]
}
```

- `additions`：补录多代后代。父母必须已在包内，或在同次补录中声明；补录形成环
  （牛成为自己的祖先）、父号既非包内牛也非包内批号、母号缺失或母号写成批号，均返回
  `422`。冻精批号可以直接作为补录后代的父号。
- `reports`：按**批号 + 候选序号**（或候选牛在包内的 id）补报已查明的归属。没有任何
  可行组合与上报相符、批号未知、或与包内既有查明结果冲突时返回 `422`。
- 字段别名：包可整体放在 `package` 下，也可把 `animals`/`batches`/`exported` 平铺在
  顶层；`additions` 接受 `descendants`/`offspring`，`reports` 接受
  `resolutions`/`attributions`（映射形式），`pairs` 接受 `[a, b]` 或
  `{"a": ..., "b": ...}`。

响应：

```json
{
  "feasible_attributions": [{"X": 1}, {"X": 2}],
  "results": [
    {
      "attribution": {"X": 1},
      "coefficients": [
        {"animals": ["G", "D2"], "kinship": "1/8", "numerator": 1, "denominator": 8},
        {"animals": ["G", "G"], "kinship": "1/2", "numerator": 1, "denominator": 2}
      ]
    }
  ]
}
```

### `POST /transfer/reexport`

从转入牛和同实例补录的后代中任选几头，再切一份交接包。新包保留已查明的归属
（`resolution` 随包带走），并再次按祖先闭包组织材料，所以下一家拿到的组合与系数与
保留完整系谱时一致。请求体与 `/transfer/kinship` 相同，另带 `animals`
（别名 `selected`/`transferred`/`exported`）指明本次转出的牛。

### 状态码

| 状态码 | 含义 |
| --- | --- |
| 200 | 打包 / 查询 / 再转场成功 |
| 422 | 牛号或批号未知、归属与可行组合不符、父母缺失、出现环、交接包结构损坏等 |

转场路由同样挂在前缀 `/api` 下（`/api/transfer/...`）。

## 7. 请求字段别名

| 规范字段 | 可用别名 |
| --- | --- |
| `pedigree.sires` | `sire_map`、`father_map`、`sire`、`fathers` |
| `pedigree.dams` | `dam_map`、`mother_map`、`dam`、`mothers` |
| `pedigree.batches` | `pending_batches`、`batches_to_verify`、`unresolved_batches`、`ambiguous_batches` |
| `pedigree.resolutions` | `resolved`、`resolved_batches`、`confirmed` |
| `dams` | `cows`、`mothers`、`females`、`animals_to_mate` |
| `bulls` | `candidates`、`studs`、`capacities`（映射形式） |
| `committed` | `fixed`、`already_mated`、`done`、`completed` |
| `resolution` | `batch_resolution`、`attributions` |

`pedigree` 也可省略，把 `sires`/`dams`/`batches` 直接放在顶层；
`pedigree.animals` 可用 `{id: {sire, dam}}` 映射或 `[{id, sire, dam}]` 列表代替两个父号表。
`bulls` 可以是 `{"B1": 2, "B2": 1}` 形式的容量映射，或字符串数组
（未给容量时默认为母牛数）。

## 8. 目录

```
app/
  pedigree.py          系谱模型、批次归属枚举、精确亲缘/近交计算
  planner.py           min-max 配种表搜索、名额与已实施配对处理
  fractions.py         分数格式化
  schemas.py           配种 API 的 Pydantic 请求/响应模型与别名归一化
  transfer.py          交接包切分/载入、祖先闭包、补录、归属上报、亲缘查询、再转场
  transfer_schemas.py  转场 API 的 Pydantic 请求/响应模型与别名归一化
  main.py              FastAPI 路由
tests/
  test_pedigree.py            已知系谱系数、批次、校验
  test_kinship_reference.py   与加性关系矩阵实现的随机交叉验证
  test_planner.py             名额、最坏值、已实施配对、重排
  test_planner_bruteforce.py  小规模穷举对照
  test_api.py                 配种 HTTP 端到端
  test_transfer.py            交接包领域逻辑、隐私、保真（含随机交叉验证）
  test_transfer_api.py        转场 HTTP 端到端（含三场流转全链路）
Dockerfile / docker-compose.yml
```
