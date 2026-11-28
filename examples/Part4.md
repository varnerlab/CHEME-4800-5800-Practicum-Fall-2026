# Part 4 example — One statement through the queue and the stack

This example follows one statement of a text circuit file through the
`tokenize(...)` function and the `parsestatement(...)` function.

## The input

The input is line 7 of [feedback.txt](../data/feedback.txt).

```text
Gene R is activated by protein X.
```

## The output of the tokenizer

The `tokenize(...)` function reads the statement character by character and
returns a queue of eight tokens, front first.

| Position | Kind | Text |
| ---: | --- | --- |
| 1 | `GENE` | `Gene` |
| 2 | `NAME` | `R` |
| 3 | `IS` | `is` |
| 4 | `ACTIVATED` | `activated` |
| 5 | `BY` | `by` |
| 6 | `PROTEIN` | `protein` |
| 7 | `NAME` | `X` |
| 8 | `PERIOD` | `.` |

The tokenizer recognizes a keyword without regard to case, so `Gene` and
`gene` both give the kind `GENE`. Each token keeps its text as written in the
file. A word that is not a keyword is a `NAME`, so a keyword such as `by`
cannot be a gene name. The tokenizer skips spaces and rejects any other
character, such as `!`, with an error that starts with the location of the
statement, for example `data/feedback.txt:7`.

## The output of the parser

The supplied `read_grammar()` function reads the parse table in
[grammar.toml](../data/grammar.toml). It returns the start symbol,
`Statement`, and a dictionary keyed by a grammar symbol and the kind of the
next token. Token kinds are upper case, and grammar symbols are capitalized
words.

The `parsestatement(...)` function pushes the start symbol onto a stack of
expected symbols and repeats one step until the stack is empty. Each step pops
the top symbol and peeks at the front token of the queue. When the symbol is a
token kind, it must match the kind of the front token, and the front token
then leaves the queue. When the symbol is a grammar symbol, the step replaces
it with the symbols that the parse table gives for the kind of the front
token. These symbols are pushed in reverse, so that the first one ends up on
top. The table shows each step for the queue above, with the top of the stack
on the left.

| Step | Stack | Front token | Action |
| ---: | --- | --- | --- |
| 1 | `Statement` | `Gene` | Replace `Statement` on `GENE` with `GENE NAME GeneTail` |
| 2 | `GENE NAME GeneTail` | `Gene` | Match `GENE` |
| 3 | `NAME GeneTail` | `R` | Match `NAME` |
| 4 | `GeneTail` | `is` | Replace `GeneTail` on `IS` with `IS Passive BY PROTEIN NAME PERIOD` |
| 5 | `IS Passive BY PROTEIN NAME PERIOD` | `is` | Match `IS` |
| 6 | `Passive BY PROTEIN NAME PERIOD` | `activated` | Replace `Passive` on `ACTIVATED` with `ACTIVATED` |
| 7 | `ACTIVATED BY PROTEIN NAME PERIOD` | `activated` | Match `ACTIVATED` |
| 8 | `BY PROTEIN NAME PERIOD` | `by` | Match `BY` |
| 9 | `PROTEIN NAME PERIOD` | `protein` | Match `PROTEIN` |
| 10 | `NAME PERIOD` | `X` | Match `NAME` |
| 11 | `PERIOD` | `.` | Match `PERIOD` |

After step 11, the stack and the queue are both empty, so the statement is
complete. The `parsestatement(...)` function passes the eight matched tokens
to the supplied `statement_record(...)` function and returns the record that
the `statement_record(...)` function builds.

```julia
Dict("statement" => "edge", "source" => "X", "target" => "R", "effect" => "activates")
```

The statements `Gene X.` and `Gene X is activated by protein Y.` start with
the same two tokens, `GENE NAME`. The grammar therefore matches those two
tokens first and lets the symbol `GeneTail` decide at step 4, when the next
token is either `PERIOD` or `IS`. When a token kind does not match, when the
parse table has no entry for a step, or when the queue runs out early or has
tokens left over, the `parsestatement(...)` function throws an error that
starts with the location.

## How to use this example

Write the `tokenize(...)` function first. The Part 4 check "Tokenize a line
into a queue" tokenizes this statement, and when the check fails, the report
lists the kinds and texts that your function returned. Then write the
`parsestatement(...)` function. The check "Parse each statement form with the
stack" parses this statement and the five other statement forms. When that
check fails, print the stack at each step of your function and compare it
with the table above.
