# Modules

A module is a script file with functions and variables for other scripts, e.g. readers and writers of file formats. A script
imports it with `import foo`, and then uses its functions and variables as `foo.f(x)` and `foo.x`. A module runs once, when it is
imported. It has its own variables and functions, separate from those of the script importing it. The implementation is in
[`src/script/interp.c`](../src/script/interp.c) (import, scopes) and [`src/script/parser.c`](../src/script/parser.c) (declaration
and rules).

## Usage

```
import onecol                       # onecol.jbs
import "dir/gzip.jbs"               # A file, imported as gzip
onecol.write("a.dat", spectrum("sim"))
print gzip.module.version, gzip.file
```

| Name | Description |
|---|---|
| `foo.x` | Variable `x` of module `foo`, read only: only the module itself changes its variables. |
| `foo.f(x)` | Function `f` of module `foo`. It runs in the module: it uses the variables and functions of the module. |
| `foo.file` | The file of the module (full path). |
| `foo.module` | Information of the module, a record (see [Declaration](#declaration)), e.g. `foo.module.version`. |

`import foo` looks for `foo.jbs` in the directory of the importing script, then in the current directory, then in the user module
directory (`~/.jabs/modules`, on Windows `%APPDATA%\jabs\modules`). A module is imported once: importing it again is an error.
`undefine foo` removes it, as does `reset`. Modules can import other modules. Those imports are the module's own: the script
importing `foo` does not see the modules `foo` imports. Imports can be nested 8 levels deep, counting the main script (the same
limit applies to `load script`). A circular import is an error.

## Declaration

A module starts with a module declaration. Only comments can be before it. The declaration can carry information as a record of
constant values (strings, numbers and lists of them). Any fields can be used; these are the usual ones:

```
# 1-column ASCII spectra
module {version: "1.0", authors: ["A. Author"], license: "GPL-2.0-or-later", description: "1-column ASCII spectra"}
```

`module` alone is enough. Importing a file without a declaration is an error. A module file can not be run or loaded with
`load script`, only imported. Tools check it as a module: `jabs --check foo.jbs` and the QJaBS editor apply the rules of modules to it.

## Variables and functions

The variables of a module are the names assigned at its top level, outside of functions. That includes assignments in blocks (`if`,
loops), loop variables of top level loops and names declared with `private`. Functions of the module use these variables directly:

```
module
count = 0                           # Variable of the module
function add(n) = {
    count += n                      # Changes the variable of the module, foo.count elsewhere
    total = 2*count                 # Local: total is not assigned at the top level
    return total
}
```

- Other names assigned in functions are local to the call.
- Parameters are local: a parameter hides a variable of the module with the same name.
- `local x` declares a variable of the block around it, which also hides a variable of the module (see
  [syntax.md](syntax.md#local-variables)). At the top level of the module a local variable is not a variable of the module.
- `global` is an error in a module; functions do not need it.
- `eval` in a function of the module follows the same rules.

Functions see the variables of their module only, not those of the script importing it.

All names assigned at the top level become variables of the module, also temporary ones such as counters of loops that build
tables. A function that uses the same name in a loop changes the variable of the module. `--check` warns about that ("the loop
changes "i", a variable of the module"). Declare the loop variable `local` in the function (`local i` before the loop), or build
tables in functions, where the temporaries are local:

```
private function squares_make(n) = {
    t = []
    do for [i = 1:n] {
        t .= [i*i]
    }
    return t
}
private squares = squares_make(100)
```

## Private names

`private` hides variables and functions of a module from the scripts importing it. They are for the module itself, e.g. helper
functions and state. It can only be used at the top level of a module, not in functions or blocks.

```
private cache                       # Declared, no value yet
private n_calls = 0
private function helper(x) = { ... }
private half(x) = x/2
private a, b                        # Declares names, variables or functions defined elsewhere in the module
```

For another script, `foo.n_calls` and `foo.helper(1)` are errors ("n_calls is private in module foo"), reported by `--check` too.
Completion does not offer private names.

## Example

[`example/tests/helpers/gzip.jbs`](../example/tests/helpers/gzip.jbs) implements gzip and DEFLATE. Its interface is
`gzip.compress(bytes)`, `gzip.decompress(bytes)` and `gzip.crc32(bytes)`. Everything else is private: tables, the bit writer and
reader and their state. [`example/tests/helpers/onecol.jbs`](../example/tests/helpers/onecol.jbs) reads and writes 1-column
spectra and imports `gzip`. [`example/tests/modules.jbs`](../example/tests/modules.jbs) uses both.
