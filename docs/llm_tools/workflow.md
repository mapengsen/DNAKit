# Agent 工作流程

接入 DNAKit 后，Codex、Claude Code、Gemini CLI 等 AI agent 可以根据一段自然语言请求完成 DNA 分析。研究者发出请求并提供数据文件；agent 规划分析步骤，通过 MCP 查找并调用 DNAKit 工具，检查结果，最后返回结果、图表和报告。某一步没有合适的现成工具时，agent 可以编写、测试并登记一个新工具。

[![Agent 使用 DNAKit 的工作流程：研究者发出请求和数据文件；AI agent 依次规划、查找工具、判断是否适用、自我检查并报告；DNAKit 提供 Skills、MCP 工具、工具生成、工具调用和验证](../assets/images/agent_workflow.svg){ width="100%" }](../assets/images/agent_workflow.svg)

三方分工如下：

- **研究者**：用自然语言描述任务、给出数据文件，接收结果、图表和报告。
- **AI agent**：负责决策，包括规划步骤、选择工具、判断结果是否通过检查、撰写报告。任何支持 MCP 的客户端都可以担任这一角色。
- **DNAKit**：在用户自己的 Python 环境中完成计算。它提供 575 个工作流 Skills、6,120 个可通过 MCP 调用的操作、为缺失步骤生成工具的能力，以及 agent 运行的各项检查。

## 各步骤

| 步骤 | agent 做什么 | DNAKit 入口 |
| --- | --- | --- |
| 规划（Plan） | 把请求拆成若干步骤。遇到 GWAS 等常见分析时，读取相应的工作流 Skill，按其中的标准步骤和检查项执行。 | `search_dnakit_skills`、`read_dnakit_skill`；[`dnakit-plan`](skills.md#dnakit-plan) Skill |
| 查找工具（Find tools） | 按功能检索工具目录，查看候选工具的参数。 | `search_dnakit_tools`、`describe_dnakit_tool` |
| 判断是否适用（Check fit） | 根据工具说明和输入 Schema 判断能否完成这一步：能则直接调用，都不适用则生成新工具。 | `describe_dnakit_tool` |
| 工具生成（Tool generation） | 编写缺少的函数，测试并修复直到通过检查。登记后，它和其他工具一样可以被检索和调用。 | [`dnakit-tool-generation`](skills.md#dnakit-tool-generation) Skill |
| 工具调用（Tool call） | 用 JSON 参数调用工具。调用返回带类型的结果，或带错误码、说明和提示的错误，agent 可据此修正参数后重试。 | `call_dnakit_tool` |
| 自我检查（Self-evaluate） | 对照请求核对结果并运行检查；检查不通过时，回到规划或工具检索。 | — |
| 验证（Validation） | 提供上述检查：运行前按函数签名检查参数；写文件、下载模型或调用外部程序的工具须明确授权；生成的工具必须通过测试；结果可以用[评价指标](../api/features/12_evaluation.md)打分。 | — |
| 报告（Report） | 把结果、图表和简短报告交给研究者。 | — |

MCP 的八个入口见 [MCP](mcp.md) 第 5 节。

## 如何开始

1. 通过 MCP 把 DNAKit 接入 agent，最快的方法是 [MCP](mcp.md) 页开头的“一句话安装”。
2. 安装 `dnakit` Skill，让 agent 能检索 Skills 目录（见 [Skills](skills.md)）：

    ```bash
    dnakit skills install dnakit --agent claude-code   # 或 --agent codex、--agent cursor
    ```

3. 新开一个会话，描述任务并给出数据文件的路径。

## 内置 Agent

DNAKit 的 [`run_agent()`](agent.md) 不需要外部客户端，也按同样的循环运行：由 DNAKit 调用你配置的模型，模型每轮选择一个动作。`search` 和 `describe` 用于查找工具、判断是否适用，`call` 用于运行工具，`generate_tool` 用于补充缺少的工具。任务以 `finish` 结束；声称完成但未通过验证时，会回到循环继续执行。适合在 Python 脚本中使用，或在所用模型服务没有 MCP 客户端时使用。
