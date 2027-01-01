# Script syntax

JaBS scripts (`.jbs`) are commands (`set energy 2MeV`, `simulate`, `fit ...`) combined with a script language: variables,
quantities with units, strings, lists, records, expressions, functions, modules and flow control. The same syntax is used in
script files, in the interactive mode and on the QJaBS command line. `help syntax` shows a summary of this page and
`help functions` lists the functions. Scripts are checked before they are run; `jabs --check script.jbs` checks without running.

## Statements and comments

Statements are separated by newlines or `;`. A line ending with `\` continues on the next line. Comments start with `#`
(outside strings).

```
set energy 2MeV; simulate    # Two statements
th = [150deg, \
      160deg]
```

## Commands

```
set energy 2MeV              # Arguments separated by spaces. Commands can be abbreviated (set det).
set energy (E*1.1)           # Expressions in parentheses, or variables (set energy E)
load exp "data file.dat"     # File names are strings, a variable is given in parentheses: load exp (f)
```

A list or a record can not be a command argument: use an element or a field (`set det theta th[1]`, `set energy p.E`).

## Values

| Type | Examples | Notes |
|---|---|---|
| Number | `2`, `1.5e3`, `0xFF` | Hexadecimal integers have no unit, at most `0x1FFFFFFFFFFFFF` (2^53 - 1). |
| Quantity | `2 MeV`, `30tfu`, `5 keV/ns`, `1e15 at/cm2` | Number with a unit. Units can be combined. Values are stored in SI units. |
| String | `"a\tb\n"`, `'C:\data\a.dat'` | See [Strings](#strings). Converted to quantities when needed (`"30 tfu"*2` is 60 tfu). |
| List | `[150deg, 160deg]`, `[]` | See [Lists](#lists). |
| Record | `{name: "Au", E: 2MeV}` | See [Records](#records). |

Constants: `true`, `false`. Physical constants are in the `const` namespace (e.g. `const.pi`, see [Namespaces](#namespaces)).

Dimensions are checked: `1 m/m` is 1, `1 keV + 1 m` is an error. `E/1keV` and `value(E, "keV")` give the value of `E` in keV.
`print` shows quantities in a suitable unit. Unit exponents are limited to 100.

### Strings

Strings are in double quotes, with escapes `\n` (newline), `\t`, `\r`, `\\` and `\"`. Other backslashes in double quotes are errors.
Strings in single quotes are as written, `''` is a quote: `'it''s'`. Formats of `sprintf()` and `fprintf()` also understand `\n`,
`\t` and `\\` in single quotes.

## Variables

```
E = 2 MeV
E += 100keV                  # E = E + 100keV, also -= *= /= %= and .= (strings and lists)
i++                          # Adds 1 (i-- subtracts), i must be an integer (a number or a string)
print i++                    # In an expression the value is i before the change, as in C
undefine E                   # Removes a variable (or a function, or a module)
print "E = ", E              # Values separated by spaces, also print(a, b)
```

A name is either a variable or a function, not both.

### Local variables

```
do for [i = 1:3] {
    local x = 2*i            # Variable of the block until its end
    local a, b               # Declared without a value
    print x
}
print exists("x")            # 0, unless the script has a variable x (not changed by the loop)
```

`local` declares variables of the block around it: a loop body, an `if` or `else` block, a function or the file. They are known
from the declaration to the end of the block, including blocks inside it, and hide variables with the same name (global
variables, variables of a module, locals of blocks around). A loop gets a new one in each pass. The value of the declaration is
evaluated before the name is declared: `local x = x + 1` uses the `x` around. Functions called in the block do not see its local
variables, `eval` and words of commands do. A local variable can not be declared twice in a block, nor be `global`.

## Operators

| Operators | Description |
|---|---|
| `+ - * / %` | Arithmetic, `%` is the remainder. |
| `**` | Power (`2**3`). `^` is not an operator: use `**`, or `bits_xor(a, b)` for exclusive or. |
| `== != < <= > >=` | Comparisons of numbers (with dimensions). `==` and `!=` also compare lists and records. |
| `eq ne` | Comparisons of strings. |
| `&& \|\| !` | Logical and, or, not. |
| `c ? a : b` | Condition. |
| `.` | Joins strings or lists (`"a" . "b"`, `l . [x]`). |
| `s[i:j]` | Substring, the first character is 1. |

## Lists

```
th = [150deg, 160deg, 170deg]    # Elements are numbers, strings, lists or records
print th[1], th[2:3], th[2:*]    # Element (the first is 1) and slices (lists)
th[2] = 165deg                   # Changes an element, also nested (r[2][1] = 5)
th = append(th, 175deg)          # Adds elements at the end, also th .= [175deg]
do for [t in th] { print t }     # Loops over the elements, with their units
```

Lists are values: a copy (assignment, function argument) does not change when the original does. A copy shares the elements until one
of them changes, and `x = append(x, ...)` and `x .= l` add in place. `==` and `!=` compare lists; other operators are errors, use a
loop or a function. Lists of numbers with the same unit are stored compactly (bytes, 32-bit integers or doubles, whichever holds
all of them).

List functions: `len(l)`, `append(l, x, ...)`, `range(a, b [, step])`, `sum(l)`, `mean(l)`, `min(l)`, `max(l)`, `find(l, x)`,
`split(s [, sep])`, `join(l [, sep])`.

## Records

```
p = {name: "Au", E: 2MeV}        # Fields with names, values of any type
print p.E, p.th[1]
p.E = 3MeV                       # Only existing fields can be assigned
print fields(p)                  # List of the field names
```

Records are values like lists. `==` and `!=` compare all fields (in any order); other operators are errors, use a field.

### Spectra

Spectra are lists of records `{channel, energy, counts}`, with energies from the calibration of the spectrum:

```
s = spectrum("exp")              # "exp", "sim", "ref", a reaction ("RBS 197Au") or its number in "show reactions" ("1")
do for [c in s] { t += c.counts } # Optional second argument of spectrum() is the detector (number)
l = spectra()                    # List of {name, reaction, ds, data}, data as from spectrum(). Optional detector.
r = reactions()                  # Reactions as records
```

Reaction spectra use the calibration of their product (`set det calibration H ...`).

## Functions

Built-in functions include mathematics (`sqrt`, `exp`, `log`, `sin`, `atan2`, `abs`, `floor`, `min`, ...), strings (`strlen`,
`substr`, `trim`, `sprintf`, ...), quantities (`value(q [, "unit"])`, `dim(q)`, `number(s)`, `isnumber(s)`, `pm(x, dx [, "unit"])`),
isotopes and kinematics (`mass("28Si")`, `Z("Si")`, `kin_rbs(m1, m2, theta)`, `kin_nra(...)`), cross sections (`sigma_rbs(...)`,
`sigma_erd(...)`), spectra (`counts(low, high)`, `channel(E)`, `energy(ch)`) and bits on integers from 0 to 2^53 - 1 (`bits_and`,
`bits_or`, `bits_xor`, `bits_shift`). `help functions` lists all of them, `help kin_rbs` shows one.

### User functions

Functions are always called as `f(x)`, with no space before `(`. `show user` lists them.

```
sq(x) = x*x                      # An expression, evaluated at each call, may use variables and namespaces
OSi() = sample.layer[2].conc["O"]/sample.layer[2].conc["Si"]
function scan(t1, t2) = {        # Statements: commands, flow control, local variables
    do for [th = t1:t2:5] {
        set det theta th*1deg
        simulate
    }
    return fit.chisq             # Value of the call. "return" alone or the end of the function: no value.
}
scan(150, 170)                   # A call as a statement, its value (if any) is not used
```

Variables assigned in a function (also loop variables) are local. `global n` in the function writes the global variable `n`
instead. In modules functions use the variables of the module directly and `global` is not used (see
[modules.md](modules.md)). `local` declares variables of a block inside the function (see above). Calls can be nested 100 deep
(also recursion).

## Flow control

```
if (x > 1) { ... } else { ... }
while (n < 5) { ...; n++ }
do for [th = 150:170:5] { set det theta th*1deg; simulate }
do for [f in "a.dat b.dat"] { load exp (f); fit fluence }   # Words of a string, or elements of a list
break, continue                  # In loops
exit                             # Stops the script, exit error "message" with an error
again:                           # A jump target: a name and ":" on its own line
jump again                       # Continues after the target
```

Jump targets in the same block or in blocks around it can be jumped to (also out of loops), not into a block or out of a function.

`eval "set energy 2MeV"` runs a string as a script. In a function it runs in the function: it sees parameters and locals, and new
variables are locals. Loaded scripts run at the top level.

## Tests

```
assert(n == 3)                   # Error "assertion failed: n == 3" (with file and line) if the condition is false
assert(x > 0, "x is " . x)       # The message is added to the error
```

## Script arguments

```
load script "fit.jbs" a.dat 165deg   # Also on the command line: jabs fit.jbs -- a.dat 165deg
f = arg()                            # Takes the next argument (a string, converted to a number when needed)
th = arg("165deg")                   # The default, if no arguments are left. nargs() is the number left.
```

Each script has its own arguments. `jabs -e 'th = 165deg' fit.jbs` runs statements before the scripts.

## Files

```
f = fopen("out.csv", "w")        # Opens a file for writing ("a" appends), f is a handle
fprint(f, th, E)                 # Writes like print: values separated by spaces and a newline
fprintf(f, "%g,%g\n", th, E)     # Formatted like sprintf(), no newline unless "\n" is given
fclose(f)                        # Files are also closed by "reset" and when JaBS exits
f = fopen("a.gz", "wb")          # Binary ("ab" appends)
fwrite(f, [31, 139])             # Writes bytes, integers from 0 to 255
l = readlines("a.dat")           # Lines of a file, a list of strings
b = string_bytes(s)              # Bytes of a string
```

File functions can not be used in `err()` or `result()`.

## Modules

```
import foo                       # Runs foo.jbs once, its variables and functions are then foo.x and foo.f(x)
import "dir/foo.jbs"             # A file, also imported as foo
```

A module starts with a declaration (`module {version: "1.0", ...}`) and can have private variables and functions
(`private x = 1`). See [modules.md](modules.md).

## Namespaces

Simulation, fit, detectors and sample can be read as values (`show members` lists them):

| Names | Description |
|---|---|
| `sim.energy`, `det[1].theta`, `det["name"].theta` | Simulation and detectors. |
| `fitvar.thick1`, `fitvar.thick1.err` | Fit variables (`show fit variables`) and errors of the last fit. |
| `fit.chisq`, `fit.vars` | Fit results, variables of the last fit (separated by spaces). |
| `fit.covar[a][b]`, `fit.corr[a][b]` | Covariance and correlation (`a` and `b`: e.g. `"thick1"` or 2 in `fit.vars`). |
| `sample.n_layers`, `sample.layer[1].thickness`, `sample.layer[1].conc["Si"]`, `sample.layer[1].areal["Si"]`, `sample.areal["Au"]` | Sample. `sample.areal` is the sum of the layers, also for depth profiles (the concentration is linear between points). |
| `const.c`, `const.e`, `const.h`, `const.hbar`, `const.k_B`, `const.N_A`, `const.u`, `const.m_e`, `const.m_p`, `const.m_n`, `const.eps0`, `const.alpha`, `const.r_e`, `const.pi` | Physical constants (SI), e.g. `value(2MV*const.e, "MeV")`. |
| `script.file`, `script.line`, `script.function` | Where the expression is (`function` is `""` outside functions). |

Simulation, detectors and fit variables can be written (e.g. `fitvar.thick1 = 30tfu`) after `set strict false`.

### Uncertainties

`err(expression)` is the uncertainty of the expression from the last fit, propagated using the covariances of the fit variables.
`result(expression [, "unit"])` is `pm(expression, err(expression))`, e.g. `result(OSi())`, `result(sample.areal["Au"])` or
`result(sample.layer[2].conc["O"], "%")`. Give `err()` and `result()` an expression or a function, not a variable: variables are
constants (a variable computed from simulation, fit or sample values gives a warning). `err()` and `result()` evaluate the
expression many times. Functions in it must not have side effects (commands, assignments to global variables or namespaces,
`eval`, `exit`).
