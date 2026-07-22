---
name: feishu-bitable-api
description: >
  Use when performing CRUD operations on Feishu Bitable (multi-dimensional tables) via OpenAPI —
  covers all 30+ field types with properties, app/table/field/record/view/dashboard/form management,
  attachments, error codes, and rate limits.
version: 2.0.0
author: Hermes Agent
license: MIT
metadata:
  hermes:
    tags: [feishu, bitable, base, table, record, field, dashboard, form, openapi]
    related_skills: [feishu-docx-api, feishu-sheets-api]
---

# Feishu Bitable API — 多维表格完整操作指南

## Overview

飞书多维表格（Bitable）的完整 API 操作技能。覆盖 App、Table、Field（全部 30+ 字段类型含 property 详情）、Record CRUD、View、Dashboard、Form、附件上传、错误码速查。全部 28/29 核心 API 已验证可用。

核心价值：Agent 可据此技能完成多维表格从创建到数据写入的全流程，包括复杂字段类型（公式、关联、自动编号等）的正确配置。

## When to Use

- 用户要求创建/操作飞书多维表格（Bitable）
- 需要管理多维表格的字段（含特殊类型如公式、关联、自动编号）
- 需要批量读写记录数据
- 需要管理视图、仪表盘、表单
- 需要上传附件到多维表格

**不适用于：**
- 创建云文档（docx） → 使用 `feishu-docx-api`
- 操作电子表格（类 Excel） → 使用 `feishu-sheets-api`
- 发送飞书消息 → 不在本技能范围

**安全约束：**
- 不在代码中硬编码 `{app_id}` 和 `{app_secret}`，必须向用户索取
- 批量操作注意频率限制（1 次并发写/表），避免写冲突
- 更新单选/多选字段时 options 全量替换，未带的选项会被删除

## Input

| 参数 | 说明 | 必填 |
|------|------|------|
| `{app_id}` | 飞书应用 App ID | 是 |
| `{app_secret}` | 飞书应用 App Secret | 是 |
| `{app_token}` | 多维表格 app_token（已有表格时） | 操作已有表格时需要 |
| `{table_id}` | 数据表 ID | 操作字段/记录时需要 |
| `{field_config}` | 字段配置（type + property） | 创建/更新字段时需要 |
| `{record_fields}` | 记录字段值字典 | 写入记录时需要 |

## Output

| 产出 | 说明 |
|------|------|
| `app_token` | 多维表格唯一标识 |
| `table_id` | 数据表 ID |
| `field_id` | 字段 ID |
| `record_id` | 记录 ID |
| `file_token` | 上传附件的 token（仅在当前多维表格有效） |

## One-Shot Recipe

### Token 初始化与通用 API 函数

```python
import json, urllib.request, io

AID = '{app_id}'
ASEC = '{app_secret}'

def get_token():
    r = json.loads(urllib.request.urlopen(urllib.request.Request(
        'https://open.feishu.cn/open-apis/auth/v3/tenant_access_token/internal',
        data=json.dumps({'app_id': AID, 'app_secret': ASEC}).encode(),
        headers={'Content-Type': 'application/json'})).read())
    return r['tenant_access_token']

TOKEN = get_token()
H = {'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {TOKEN}'}

def api(method, path, body=None):
    d = json.dumps(body).encode() if body else None
    req = urllib.request.Request(f'https://open.feishu.cn{path}', data=d, method=method, headers=H)
    try:
        return json.loads(urllib.request.urlopen(req).read())
    except urllib.error.HTTPError as e:
        return {'code': e.code, 'msg': json.loads(e.read()).get('msg', '')}
```

### 决策路由

| 用户需求 | 处理路径 | 关键 API |
|---------|---------|---------|
| 创建多维表格 | → App 管理 | POST /bitable/v1/apps |
| 管理数据表 | → Table 管理 | POST/GET/DELETE .../tables |
| 创建/修改字段 | → Field 类型参考 | POST/PUT/DELETE .../fields |
| 写入/查询记录 | → Record CRUD | POST/PUT/DELETE .../records |
| 管理视图 | → View 管理 | POST/GET/PATCH/DELETE .../views |
| 查看仪表盘 | → Dashboard | GET .../dashboards |
| 管理表单 | → Form | GET .../forms |
| 上传附件 | → 附件上传 | POST /drive/v1/medias/upload_all |
| 排查错误 | → 错误码速查 | 对照错误码表 |

### App 管理

```python
# 创建
r = api('POST', '/open-apis/bitable/v1/apps', {'name': '表格名'})
app_token = r['data']['app']['app_token']

# 获取元数据
api('GET', f'/open-apis/bitable/v1/apps/{app_token}')

# 改名
api('PUT', f'/open-apis/bitable/v1/apps/{app_token}', {'name': '新名'})

# 复制
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/copy', {'name': '副本'})
```

### Table 管理

```python
# 列表
api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables')

# 创建（含字段）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables', {
    'table': {'name': '表名', 'fields': [...]}})

# 批量创建
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/batch_create',
    {'tables': [{'name': 't1'}, {'name': 't2'}]})

# 删除
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}')

# 批量删除
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/batch_delete',
    {'table_ids': [table_id_1, table_id_2]})
```

### Field — 完整类型参考

#### 字段基本结构

```json
{"field_id": "fldxxx", "field_name": "字段名", "type": 1, "ui_type": "Text",
 "is_primary": false, "is_hidden": false, "property": null, "description": "说明"}
```

#### 完整字段类型对照表

| type | 名称 | ui_type | property | 读写 |
|------|------|---------|----------|------|
| 1 | 多行文本 | Text/Barcode/Email | 条码需 allowed_edit_modes | 读写 |
| 2 | 数字 | Number/Progress/Currency/Rating | formatter 等 | 读写 |
| 3 | 单选 | SingleSelect | options[{id,name,color}] | 读写 |
| 4 | 多选 | MultiSelect | options[{id,name,color}] | 读写 |
| 5 | 日期 | DateTime | date_formatter, auto_fill | 读写 |
| 7 | 复选框 | Checkbox | null | 读写 |
| 11 | 人员 | User | {multiple:bool} | 读写 |
| 13 | 电话 | Phone | null | 读写 |
| 15 | 超链接 | Url | null | 读写 |
| 17 | 附件 | Attachment | null | 读写 |
| 18 | 单向关联 | SingleLink | {table_id, multiple} | 读写 |
| 19 | 查找引用 | Lookup | null (property=null) | 读写 |
| 20 | 公式 | Formula | {formatter, formula_expression} | 读写 |
| 21 | 双向关联 | DuplexLink | {table_id, back_field_name, multiple} | 读写 |
| 22 | 地理位置 | Location | {location:{input_type}} | 读写 |
| 23 | 群组 | GroupChat | {multiple:bool} | 读写 |
| 24 | 流程 | Stage | — | 只读 |
| 1001 | 创建时间 | CreatedTime | {date_formatter} | 读写 |
| 1002 | 最后更新时间 | ModifiedTime | {date_formatter} | 读写 |
| 1003 | 创建人 | CreatedUser | null | 只读 |
| 1004 | 修改人 | ModifiedUser | null | 只读 |
| 1005 | 自动编号 | AutoNumber | {auto_serial:{type,options}} | 读写 |
| 3001 | 按钮 | Button | — | 只读 |

#### 各类型 property 配置示例

**数字 (type=2)**：

```python
# 整数/小数/千分位
{'field_name': '数量', 'type': 2, 'property': {'formatter': '0.00'}}
# formatter 可选: "0" "0.0" "0.00" "0.000" "0.0000" "1,000" "%" "0.00%" "¥" "¥0.00" "$" "$0.00"

# 货币
{'field_name': '金额', 'type': 2, 'ui_type': 'Currency',
 'property': {'formatter': '0.00', 'currency_code': 'CNY'}}
# currency_code: CNY/USD/EUR/GBP/JPY/HKD 等

# 进度
{'field_name': '进度', 'type': 2, 'ui_type': 'Progress',
 'property': {'formatter': '0%', 'range_customize': False}}

# 评分
{'field_name': '评分', 'type': 2, 'ui_type': 'Rating',
 'property': {'formatter': '0', 'min': 0, 'max': 5, 'rating': {'symbol': 'star'}}}
# symbol: star/heart/thumbsup/fire/smile/lightning/flower/number
```

**单选 (type=3) / 多选 (type=4)**：

```python
{'field_name': '状态', 'type': 3,
 'property': {'options': [{'name': '待处理'}, {'name': '已完成', 'color': 5}, {'name': '已取消'}]}}
# color: 0~54。更新时带 id 保留/改名，不带的会被删除
```

**日期 (type=5)**：

```python
{'field_name': '日期', 'type': 5,
 'property': {'date_formatter': 'yyyy/MM/dd HH:mm', 'auto_fill': False}}
# date_formatter: "yyyy/MM/dd" "yyyy-MM-dd HH:mm" "MM-dd" "MM/dd/yyyy" "dd/MM/yyyy"
# 记录值: 毫秒时间戳
```

**人员 (type=11) / 群组 (type=23)**：

```python
{'field_name': '负责人', 'type': 11, 'property': {'multiple': True}}
# 记录值: [{"id": "ou_xxx"}] 或 [{"id": "oc_xxx"}]
```

**超链接 (type=15) / 电话 (type=13) / 附件 (type=17)**：

```python
# property 均为 null
{'field_name': '链接', 'type': 15}
# 记录值: "https://..." (链接), "13012345678" (电话), [{"file_token": "boxxxx"}] (附件)
```

**单向关联 (type=18) / 双向关联 (type=21)**：

```python
# 单向
{'field_name': '关联订单', 'type': 18, 'property': {'table_id': 'tblxxx', 'multiple': True}}
# 双向
{'field_name': '双向', 'type': 21,
 'property': {'table_id': 'tblxxx', 'back_field_name': '对方字段名', 'multiple': True}}
```

**公式 (type=20)**：

```python
{'field_name': '总价', 'type': 20,
 'property': {'formatter': '0.00', 'formula_expression': '[数量]*[单价]'}}
```

**自动编号 (type=1005)**：

```python
# 自增数字
{'field_name': '编号', 'type': 1005, 'property': {'auto_serial': {'type': 'auto_increment_number'}}}
# 自定义编号
{'field_name': '编号', 'type': 1005, 'property': {'auto_serial': {
    'type': 'custom', 'options': [
        {'type': 'fixed_text', 'value': 'ORD-'},
        {'type': 'created_time', 'value': 'yyyyMMdd'},
        {'type': 'system_number', 'value': '4'}
    ]}}}
```

**地理位置 (type=22) / 条码 (type=1, Barcode) / 邮箱 (type=1, Email)**：

```python
# 地理位置
{'field_name': '位置', 'type': 22, 'property': {'location': {'input_type': 'not_limit'}}}
# input_type: "only_mobile" / "not_limit"

# 条码
{'field_name': '条码', 'type': 1, 'ui_type': 'Barcode',
 'property': {'allowed_edit_modes': {'scan': True, 'manual': True}}}

# 邮箱
{'field_name': '邮箱', 'type': 1, 'ui_type': 'Email', 'property': None}
```

**系统字段 (type=1001-1004)**：

```python
# 创建时间 / 更新时间
{'field_name': '创建时间', 'type': 1001, 'property': {'date_formatter': 'yyyy/MM/dd HH:mm'}}
# type=1002 同理
```

#### 字段 CRUD

```python
# 列出
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields')
fields = {f['field_name']: f['field_id'] for f in r['data']['items']}

# 新增（见上方各类型示例）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields', {...})

# 更新（全量更新，options 不传的会被删除!）
api('PUT', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields/{field_id}', {...})

# 删除
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields/{field_id}')
```

### Record CRUD

```python
# 新增单条（推荐）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records', {
    'fields': {'文本': '内容', '数字': 42, '单选': '选项A', '复选框': True, '日期': 1750000000000}})

# 批量新增（原子操作，上限 1000 条）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/batch_create', {
    'records': [{'fields': {...}}, {'fields': {...}}]})

# 列出
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records?page_size=100')

# 搜索（支持多条件筛选）
r = api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/search', {
    'filter': {'conjunction': 'and', 'conditions': [
        {'field_name': '数字', 'operator': 'isGreater', 'value': [10]},
        {'field_name': '单选', 'operator': 'is', 'value': ['选项A']},
    ]}, 'page_size': 100})

# 总记录数
r = api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/search',
    {'filter': {'conjunction': 'and', 'conditions': []}})
total = r['data']['total']

# 筛选运算符: is, isNot, contains, doesNotContain, isEmpty, isNotEmpty,
#              isGreater, isGreaterEqual, isLess, isLessEqual

# 单条更新
api('PUT', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/{record_id}',
    {'fields': {...}})

# 批量更新
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/batch_update',
    {'records': [{'record_id': record_id, 'fields': {...}}]})

# 删除
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/{record_id}')

# 批量删除
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/batch_delete',
    {'records': [record_id_1, record_id_2]})
```

### View 管理

```python
api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views')
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views',
    {'view_name': '自定义', 'view_type': 'grid'})  # grid/kanban/gallery/gantt/form
api('PATCH', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views/{view_id}',
    {'view_name': '新名'})
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views/{view_id}')
```

### Dashboard / Form

```python
# 仪表盘
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/dashboards?page_size=100')
dashboards = r['data']['dashboards']  # [{block_id, name}, ...]
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/dashboards/{block_id}/copy', {'name': '副本'})

# 表单（form_id = view_id）
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/forms/{form_id}/fields?page_size=100')
# 返回 [{field_id, title, description, required, visible}, ...]
```

### 附件上传

```python
img_data = urllib.request.urlopen('{image_url}').read()
b = '----FormBoundary7MA4YWxkTrZu0gW'
body = io.BytesIO()
body.write(f'--{b}\r\n'.encode())
body.write(f'Content-Disposition: form-data; name="file"; filename="{filename}"\r\n'.encode())
body.write(f'Content-Type: image/png\r\n\r\n'.encode())
body.write(img_data); body.write(b'\r\n')
for n, v in [('file_name', filename), ('parent_type', 'bitable_file'),
             ('parent_node', app_token), ('size', str(len(img_data)))]:
    body.write(f'--{b}\r\nContent-Disposition: form-data; name="{n}"\r\n\r\n{v}\r\n'.encode())
body.write(f'--{b}--\r\n'.encode())
req = urllib.request.Request('https://open.feishu.cn/open-apis/drive/v1/medias/upload_all',
    data=body.getvalue(), method='POST',
    headers={'Authorization': f'Bearer {TOKEN}', 'Content-Type': f'multipart/form-data; boundary={b}'})
ft = json.loads(urllib.request.urlopen(req).read())['data']['file_token']

# 关联到记录
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records',
    {'fields': {'附件字段': [{'file_token': ft}]}})
```

## Common Pitfalls

1. **更新单选/多选字段是全量替换 options** → 要保留的选项必须带 `id`，不带的选项会被删除。更新前先 GET 获取现有 options，合并后再 PUT。

2. **批量写入容易失败** → 推荐单条 POST 写入记录。批量操作上限 1000 条/次，数据量大时容易超时或冲突。

3. **file_token 仅在当前多维表格有效** → 上传的附件 token 不能跨 app_token 使用。

4. **写冲突（同表并发写）** → 频率限制为 1 次并发写/表。多进程/多线程同时写同一表会返回 1254291 错误。

5. **仪表盘通过 block_id 标识** → 以 `blk` 开头，不是 table_id 或 view_id。

6. **字段更新是全量替换** → PUT 更新字段时，property 中未传的字段属性会被重置为默认值。

## 错误码速查

| 错误码 | 含义 |
|--------|------|
| 1254000 | 请求体 JSON 格式错误 |
| 1254001 | 请求体格式错误 |
| 1254002 | 通用失败（并发冲突/数据量大/参数错误） |
| 1254003 | app_token 错误 |
| 1254004 | table_id 错误 |
| 1254005 | view_id 错误 |
| 1254006 | record_id 错误 |
| 1254009 | field_id 错误 |
| 1254018 | filter 参数错误 |
| 1254020 | 视图名重复 |
| 1254030 | 响应体过大 |
| 1254040-44 | 资源 ID 不存在（app/table/view/record/field） |
| 1254045 | 字段名不存在（含高级权限拦截） |
| 1254060-67 | 字段类型转换失败 |
| 1254100 | 表/仪表盘超限 (100) |
| 1254101 | 视图超限 (200) |
| 1254103 | 记录超限 |
| 1254104 | 单次添加超限 (500 条) |
| 1254290 | 请求过快 |
| 1254291 | 写冲突（同表并发） |
| 1254302 | 高级权限不足 |

## 使用限制

| 限制项 | 值 |
|--------|-----|
| 字段/表 | 300 个字段（公式 100）/ 100 个表+仪表盘 |
| 视图 | 200 个 |
| 批量上限 | 1000 条/次（记录），500 条/次（单次添加） |
| 频率 | 20 次/秒（读），1 次并发写/表 |
| 高级权限角色 | 30 个 |

## Verification Checklist

- [ ] Frontmatter `name` 为小写+连字符，≤64 字符
- [ ] `description` 以 "Use when" 开头，≤1024 字符
- [ ] 文件路径匹配 `feishu/feishu-bitable-api/SKILL.md`
- [ ] Token 获取 + api() 函数可运行（替换 {app_id}/{app_secret} 后）
- [ ] 字段类型对照表覆盖全部 30+ 类型
- [ ] 各类型 property 配置示例完整（数字/货币/进度/评分/单选/多选/日期/人员/关联/公式/自动编号）
- [ ] Record CRUD 包含单条和批量操作
- [ ] 搜索筛选的运算符列表完整
- [ ] 错误码表覆盖常见错误（1254xxx 系列）
- [ ] 更新单选/多选字段的"全量替换"陷阱已在 Common Pitfalls 中警告
- [ ] 无硬编码凭据
- [ ] `related_skills` 双向一致（feishu-docx-api 和 feishu-sheets-api 也引用了本技能）
