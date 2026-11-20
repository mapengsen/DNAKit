# Agent workflow

With DNAKit connected, an AI agent such as Codex, Claude Code or Gemini CLI can carry out a DNA analysis from one natural-language request. The researcher sends the request and the data files. The agent plans the analysis, finds DNAKit tools through MCP and calls them, checks the results, and returns results, figures and a report. If no existing tool fits a step, the agent can write, test and register a new one.

[![Agent workflow with DNAKit: the researcher sends a request with data files; the AI agent plans, finds tools, checks fit, self-evaluates and reports; DNAKit provides Skills, MCP tools, tool generation, tool calls and validation](../assets/images/agent_workflow.svg){ width="100%" }](../assets/images/agent_workflow.svg)

The work is split between three roles:

- **Researcher:** describes the task in plain language, points to the data files, and receives the results, figures and report.
- **AI agent:** makes the decisions. It plans the steps, chooses the tools, judges whether the results pass the checks, and writes the report. Any client that supports MCP can take this role.
- **DNAKit:** does the computation in your own Python environment. It provides 575 workflow Skills, 6,120 operations that can be called through MCP, tool generation for missing steps, and the checks that the agent runs.

## Steps

| Step | What the agent does | DNAKit entry point |
| --- | --- | --- |
| Plan | Breaks the request into steps. For a common kind of analysis, such as a GWAS, it loads a workflow Skill that gives the standard steps and checks. | `search_dnakit_skills`, `read_dnakit_skill`; the [`dnakit-plan`](skills.md#plan-a-complex-task-with-dnakit-plan) Skill |
| Find tools | Searches the catalogue by capability and reads the parameters of the candidate tools. | `search_dnakit_tools`, `describe_dnakit_tool` |
| Check fit | Decides from a tool's description and input schema whether it does the step. If it does, the agent calls it. If no tool fits, it generates one. | `describe_dnakit_tool` |
| Tool generation | Writes the missing function, tests it and repairs it until the checks pass. After it is registered, it is found and called like any other tool. | the [`dnakit-tool-generation`](skills.md#build-a-missing-tool-with-dnakit-tool-generation) Skill |
| Tool call | Calls the tool with JSON arguments. The call returns a typed result, or an error with a code, a message and a hint, so the agent can fix its arguments and try again. | `call_dnakit_tool` |
| Self-evaluate | Compares the results with the request and runs the checks. If a check fails, it goes back to planning or to the tool search. | — |
| Validation | Provides the checks. Arguments are checked against the tool's signature before it runs. Tools that write files, download models or run external programs need explicit permission. Generated tools must pass their tests. Results can be scored with [evaluation metrics](../api/features/12_evaluation.md). | — |
| Report | Returns the results, figures and a short report to the researcher. | — |

The eight MCP entry points are described in [MCP](mcp.md#5-mcp-entry-points-available-to-the-agent).

## Set it up

1. Connect DNAKit to your agent through MCP. The quickest way is the [one-prompt install](mcp.md#recommended-install-with-one-prompt).
2. Install the `dnakit` Skill, which lets the agent search the Skills catalogue (see [Skills](skills.md)):

    ```bash
    dnakit skills install dnakit --agent claude-code   # or --agent codex, --agent cursor
    ```

3. Start a new session and describe your task, giving the paths to your data files.

## Built-in Agent

DNAKit's [`run_agent()`](agent.md) runs the same loop without an external client. DNAKit calls the model you configure, and the model picks one action per round: `search` and `describe` find tools and check whether they fit, `call` runs a tool, and `generate_tool` adds a missing one. The task ends with `finish`, and a claimed completion that fails validation goes back into the loop. Use it from Python scripts or when your model provider has no MCP client.
