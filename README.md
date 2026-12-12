# 保种场配种排表服务 / Conservation-Farm Mating Planner

一个精确计算近交系数的配种 API：接收系谱、待核冻精批号和本轮候选公牛名额，
返回每头母牛的配对，以及**整轮预期后代近交系数之和的最坏值**（以最简分数表示）。

- 近交系数与亲缘系数全程用 `fractions.Fraction` 精确计算，不出现浮点误差。
- 每批冻精只可能来自两头公牛之一；同一批冻精的所有后代一定同父。
- 最多三批待核，各批归属互相独立；枚举全部 `2^k` 种归属并取最坏值。
- 名额不足时返回 `409`（或 `?soft_errors=true` 时返回 `200` + `feasible=false`）。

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

## 6. 请求字段别名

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

## 7. 目录

```
app/
  pedigree.py    系谱模型、批次归属枚举、精确亲缘/近交计算
  planner.py     min-max 配种表搜索、名额与已实施配对处理
  fractions.py   分数格式化
  schemas.py     Pydantic 请求/响应模型与别名归一化
  main.py        FastAPI 路由
tests/
  test_pedigree.py            已知系谱系数、批次、校验
  test_kinship_reference.py   与加性关系矩阵实现的随机交叉验证
  test_planner.py             名额、最坏值、已实施配对、重排
  test_planner_bruteforce.py  小规模穷举对照
  test_api.py                 HTTP 端到端
Dockerfile / docker-compose.yml
```
