---
name: feishu-docx-api
description: >
  Use when creating or editing Feishu cloud documents (docx) via OpenAPI — supports headings,
  paragraphs, lists, tables, images, code blocks, dividers, columns, equations, file attachments,
  and collaborator management. Also covers Bitable (multi-dimensional table) creation within documents.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [feishu, docx, document, cloud, bitable, openapi]
    related_skills: [feishu-bitable-api, feishu-sheets-api]
---

# Feishu Docx API — Cloud Document Creation & Editing

## Overview

Create rich-text cloud documents (docx) via Feishu OpenAPI. Supports all
verified-available block types (text, headings, lists, code blocks, quotes,
todos, dividers, columns, tables, images, file attachments, equations), the
three-step image upload method, stepwise table creation, collaborator
permission management, and basic Bitable operations.

Core value: the Agent can complete the whole flow from "creating a blank
document" to "filling complete rich-text content" without consulting the
Feishu official documentation.

## When to Use

- User needs to create a Feishu cloud document / docx
- Writing rich-text content into a Feishu document (headings, paragraphs, lists, code blocks, tables, etc.)
- Inserting images or file attachments into documents
- Managing document collaborator permissions
- Embedding a Bitable into a document

**Not suitable for:**
- Deep operations on Bitable fields/records/views → use `feishu-bitable-api`
- Spreadsheet operations (Excel-like) → use `feishu-sheets-api`
- Sending Feishu messages (IM) → out of scope

**Security constraints:**
- Never hard-code `{app_id}` and `{app_secret}`; always request them from the user
- Do not proactively delete documents or transfer ownership (explicit user authorization required)
- Token valid for 2 hours; cache and reuse, refresh automatically on expiry

## Input

| Parameter | Description | Required |
|-----------|-------------|----------|
| `{app_id}` | Feishu app App ID | yes |
| `{app_secret}` | Feishu app App Secret | yes |
| `{doc_title}` | Document title | for creation |
| `{block_content}` | Block content to write (text/heading/list, etc.) | for writing |
| `{image_path_or_url}` | Local image path or remote URL | for inserting images |
| `{collaborator_open_id}` | Collaborator open_id | for permission management |

## Output

| Artifact | Description |
|----------|-------------|
| `document_id` | Created document ID (also the root block_id) |
| Feishu document URL | Document access link |
| Per-block `block_id` | For later editing/deleting |

## One-Shot Recipe

### Token initialization

```python
import json, urllib.request, io

APP_ID = '{app_id}'
APP_SECRET = '{app_secret}'

def get_token():
    url = 'https://open.feishu.cn/open-apis/auth/v3/tenant_access_token/internal'
    data = json.dumps({'app_id': APP_ID, 'app_secret': APP_SECRET}).encode()
    req = urllib.request.Request(url, data=data, headers={'Content-Type': 'application/json'})
    return json.loads(urllib.request.urlopen(req).read())['tenant_access_token']

token = get_token()
h = {'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {token}'}
```

### Decision routing

| User need | Handling path | Key API |
|-----------|---------------|---------|
| Create a document | → Create document | POST /docx/v1/documents |
| Add text/heading/list etc. | → Text blocks | POST .../blocks/{bid}/children |
| Add divider/columns | → Layout blocks | same as above |
| Add a table | → Table (three-step) | create empty table → fill cells → insert rows |
| Add an image | → Image (three-step) | create empty block → upload → replace_image |
| Add a file attachment | → File (three-step) | create empty block → upload → replace_file |
| Manage collaborators | → Collaborator management | POST/DELETE .../permissions/.../members |
| Create a Bitable | → Bitable | POST /bitable/v1/apps |
| Other/unclear | → Reject and suggest | point to the correct skill |

### Create a document

```python
url = 'https://open.feishu.cn/open-apis/docx/v1/documents'
data = json.dumps({'title': '{doc_title}'}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
result = json.loads(urllib.request.urlopen(req).read())
doc_id = result['data']['document']['document_id']
# document_id 同时也是根块（Page block）的 block_id
```

### Generic child-block creation function

```python
def create_children(doc_id, children, block_id=None):
    """在 block_id 下创建子块。block_id 默认=doc_id（根块）"""
    bid = block_id or doc_id
    url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{bid}/children'
    data = json.dumps({'children': children, 'index': -1}).encode()
    req = urllib.request.Request(url, data=data, method='POST',
        headers={'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {token}'})
    return json.loads(urllib.request.urlopen(req).read())
```

### Text blocks

**Paragraph (Text, block_type=2)** — supports bold/italic/underline/strikethrough/link:

```python
create_children(doc_id, [{
    'block_type': 2,
    'text': {
        'elements': [
            {'text_run': {'content': '粗体 ', 'text_element_style': {'bold': True}}},
            {'text_run': {'content': '斜体 ', 'text_element_style': {'italic': True}}},
            {'text_run': {'content': '链接', 'text_element_style': {
                'link': {'url': 'https://www.feishu.cn'}
            }}},
            {'text_run': {'content': ' 普通文字', 'text_element_style': {}}},
        ],
        'style': {}
    }
}])
```

**Headings H1/H2/H3 (block_type=3/4/5)**:

```python
# H1=3, H2=4, H3=5
create_children(doc_id, [{
    'block_type': 3,
    'heading1': {
        'elements': [{'text_run': {'content': '一级标题', 'text_element_style': {'bold': True}}}],
        'style': {}
    }
}])
```

**Bulleted list (block_type=12) / Ordered list (block_type=13)**:

```python
create_children(doc_id, [
    {'block_type': 12, 'bullet': {
        'elements': [{'text_run': {'content': '无序项', 'text_element_style': {}}}], 'style': {}}},
    {'block_type': 13, 'ordered': {
        'elements': [{'text_run': {'content': '有序项', 'text_element_style': {}}}], 'style': {}}},
])
```

**Code block (block_type=14)**:

```python
create_children(doc_id, [{
    'block_type': 14,
    'code': {
        'elements': [{'text_run': {'content': "print('hello')", 'text_element_style': {}}}],
        'style': {'language': 1, 'wrap': True}
    }
}])
```

**Quote (block_type=15) / Todo (block_type=17)**:

```python
create_children(doc_id, [
    {'block_type': 15, 'quote': {
        'elements': [{'text_run': {'content': '引用文字', 'text_element_style': {}}}], 'style': {}}},
    {'block_type': 17, 'todo': {
        'elements': [{'text_run': {'content': '待办项', 'text_element_style': {}}}],
        'style': {'done': False}}},
])
```

**Equations (embedded in text)**:

```python
create_children(doc_id, [{
    'block_type': 2,
    'text': {
        'elements': [{'equation': {'content': 'E=mc^2', 'text_element_style': {}}}],
        'style': {}
    }
}])
```

### Layout blocks

**Divider (block_type=22)**:

```python
create_children(doc_id, [{'block_type': 22, 'divider': {}}])
```

**Grid columns (block_type=24)**:

```python
result = create_children(doc_id, [{'block_type': 24, 'grid': {'column_size': 2}}])
col_ids = result['data']['children'][0]['children']  # [col1_id, col2_id]

for col_id in col_ids:
    create_children(doc_id, [{
        'block_type': 2,
        'text': {'elements': [{'text_run': {'content': '栏内容', 'text_element_style': {}}}], 'style': {}}
    }], block_id=col_id)
```

### Table (block_type=31) — three-step method

**Content cannot be written directly inside a table block!** The required
path is: create an empty table → get cell block_ids → add child blocks to cells.

```python
# Step 1: 创建空表（1行2列）
result = create_children(doc_id, [{
    'block_type': 31,
    'table': {'property': {'row_size': 1, 'column_size': 2}}
}])
table_id = result['data']['children'][0]['block_id']
cell_ids = result['data']['children'][0]['children']  # 按左→右、上→下顺序

# Step 2: 往每个 cell 填内容
for cell_id in cell_ids:
    create_children(doc_id, [{
        'block_type': 2,
        'text': {'elements': [{'text_run': {'content': '内容', 'text_element_style': {}}}], 'style': {}}
    }], block_id=cell_id)

# Step 3: 插入行（插入后需重新获取 block 信息以获取新 cell ID）
url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{table_id}'
patch_data = json.dumps({'insert_table_row': {'row_index': 1}}).encode()
req = urllib.request.Request(url, data=patch_data, method='PATCH', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

### Image (block_type=27) — three-step method

```python
# Step 1: 创建空图片块
result = create_children(doc_id, [{'block_type': 27, 'image': {}}])
image_id = result['data']['children'][0]['block_id']

# Step 2: 上传图片到飞书云盘
image_bytes = open('{image_path}', 'rb').read()  # 或 urllib.request.urlopen(url).read()
filename = 'image.png'
mime_type = 'image/png'
boundary = '----FormBoundary7MA4YWxkTrZu0gW'
body = io.BytesIO()
body.write(f'--{boundary}\r\n'.encode())
body.write(f'Content-Disposition: form-data; name="file"; filename="{filename}"\r\n'.encode())
body.write(f'Content-Type: {mime_type}\r\n\r\n'.encode())
body.write(image_bytes)
body.write(b'\r\n')
for name, value in [('file_name', filename), ('parent_type', 'docx_image'),
                     ('parent_node', image_id), ('size', str(len(image_bytes)))]:
    body.write(f'--{boundary}\r\n'.encode())
    body.write(f'Content-Disposition: form-data; name="{name}"\r\n\r\n{value}\r\n'.encode())
body.write(f'--{boundary}--\r\n'.encode())

upload_url = 'https://open.feishu.cn/open-apis/drive/v1/medias/upload_all'
req = urllib.request.Request(upload_url, data=body.getvalue(), method='POST',
    headers={'Authorization': f'Bearer {token}', 'Content-Type': f'multipart/form-data; boundary={boundary}'})
file_token = json.loads(urllib.request.urlopen(req).read())['data']['file_token']

# Step 3: 设置图片 token
url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{image_id}'
patch_data = json.dumps({'replace_image': {'token': file_token}}).encode()
req = urllib.request.Request(url, data=patch_data, method='PATCH', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

### File attachment (block_type=23)

```python
# Step 1: 创建空文件块（返回的是 View block，其 children[0] 才是 File block）
result = create_children(doc_id, [{'block_type': 23, 'file': {'token': ''}}])
view_block = result['data']['children'][0]
file_id = view_block['children'][0]  # 真正的 File block ID

# Step 2: 上传文件（同图片上传，修改 parent_type='docx_file', parent_node=file_id）
# ... (multipart upload, 同图片上传逻辑)

# Step 3: replace_file
url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{file_id}'
patch_data = json.dumps({'replace_file': {'token': file_token}}).encode()
req = urllib.request.Request(url, data=patch_data, method='PATCH', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

### Collaborator permission management

```python
# 添加协作者
url = f'https://open.feishu.cn/open-apis/drive/v1/permissions/{doc_id}/members?type=docx'
data = json.dumps({
    'member_type': 'openid',
    'member_id': '{collaborator_open_id}',
    'perm': 'full_access'  # full_access / edit / view
}).encode()
req = urllib.request.Request(url, data=data, method='POST',
    headers={'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {token}'})
json.loads(urllib.request.urlopen(req).read())

# 删除协作者
url = f'https://open.feishu.cn/open-apis/drive/v1/permissions/{doc_id}/members/{member_id}?type=docx'
req = urllib.request.Request(url, method='DELETE', headers={'Authorization': f'Bearer {token}'})
json.loads(urllib.request.urlopen(req).read())
```

### Basic Bitable creation

```python
# 创建多维表格
url = 'https://open.feishu.cn/open-apis/bitable/v1/apps'
data = json.dumps({'name': '表格名称'}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
app_token = json.loads(urllib.request.urlopen(req).read())['data']['app']['app_token']

# 添加数据表（含字段）
url = f'https://open.feishu.cn/open-apis/bitable/v1/apps/{app_token}/tables'
data = json.dumps({
    'table': {
        'name': '表名',
        'fields': [
            {'field_name': '字段1', 'type': 1},   # 1=文本
            {'field_name': '字段2', 'type': 2},   # 2=数字
            {'field_name': '字段3', 'type': 5},   # 5=日期
        ]
    }
}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
json.loads(urllib.request.urlopen(req).read())

# 写入记录（推荐单条 POST，批量容易失败）
url = f'https://open.feishu.cn/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records'
data = json.dumps({
    'fields': {'字段1': '值1', '字段2': 123, '字段3': '2025-01-01'}
}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

## Recommended image sizes

When inserting or generating images, choose the size by use case and preprocess
(scale/crop) to the target size before uploading:

| Use case | Recommended width (px) | Recommended height (px) | Notes |
|----------|------------------------|--------------------------|-------|
| Inline small images (icons, logos) | 200-400 | 200-400 | Mixed with body text, not too large |
| Paragraph illustrations | 600-800 | 400-600 | Explanatory figures in body text |
| Full-width banner images | 900-1200 | 300-500 | Document top or section dividers |
| Data charts (bar/line) | 800 | 500-600 | Keep 4:3 or 16:10 aspect ratio |
| Screenshots / code screenshots | 800-1000 | content-adaptive | Width not exceeding 1000 px |

**Note**: docx image blocks do not support API-level width/height parameters;
images render at original pixel size. Always scale images to the target size
before uploading.

```python
# 示例：上传前缩放图片（需要 Pillow）
from PIL import Image
import io

def resize_image(image_path, max_width=800, max_height=600):
    img = Image.open(image_path)
    img.thumbnail((max_width, max_height), Image.LANCZOS)
    buf = io.BytesIO()
    img.save(buf, format='PNG')
    return buf.getvalue()

image_bytes = resize_image('{image_path}', max_width=800, max_height=600)
```

## Common Pitfalls

1. **Tables cannot take content directly** → must follow the "create empty
table → get cell block_id → add child blocks to cells" three-step path.
Writing content directly into table elements is ignored or errors.

2. **Images must be created in three steps** → cannot create an image block in
one step. Must: create an empty image block → upload material to get file_token
→ PATCH replace_image.

3. **Images render at original pixel size** → docx image blocks do not support
API-level width/height parameters. Preprocess images to the recommended size
before uploading (see "Recommended image sizes"), otherwise large images break
the layout.

4. **File blocks return a View block** → the block returned by
`create_children` with block_type=23 is a View block; the real File block is in
its `children[0]`. replace_file must use the File block ID.

5. **Token expiry** → tenant_access_token is valid for only 2 hours. Cache the
token and refresh before expiry for long operations.

6. **Rate limits** → the update-block API limits 3 requests/second/app. Batch
creation caps at 50 blocks per batch; nested blocks cap at 1000.

7. **Grid/table auto-generate empty blocks** → each Grid column and each empty
Table cell auto-generates an empty Text block; delete these after filling
content if needed.

8. **Row/column insertion does not return new cell IDs** → GET block info again
to obtain the new cell block_ids.

9. **Callout (18) / Task (19) unavailable** → return HTTP 400 invalid param.
@mention across apps with open_id is not universal.

## Verification Checklist

- [ ] Frontmatter `name` lowercase+hyphens, ≤64 chars
- [ ] `description` starts with "Use when", ≤1024 chars
- [ ] File path matches `feishu/feishu-docx-api/SKILL.md`
- [ ] Token retrieval code runnable (after substituting {app_id}/{app_secret})
- [ ] Document creation returns document_id
- [ ] block_type numbers correct (Text=2, H1=3, H2=4, H3=5, Bullet=12, Ordered=13, Code=14, Quote=15, Todo=17, Divider=22, Grid=24, Image=27, File=23, Table=31)
- [ ] Table creation follows the three-step path (empty table → cells → child blocks)
- [ ] Image creation follows the three-step path (empty block → upload → replace_image)
- [ ] Images pre-scaled to the recommended size before uploading (see "Recommended image sizes")
- [ ] File attachments use the File block ID (not the View block ID) for replace
- [ ] Collaborator permission API includes the `type=docx` query parameter
- [ ] No hard-coded credentials (APP_ID/APP_SECRET use placeholders)
- [ ] `related_skills` bidirectionally consistent (feishu-bitable-api and feishu-sheets-api also reference this skill)
