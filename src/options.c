/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#include <getopt.h>
#include <stdio.h>
#include <string.h>

#include <jibal_defaults.h>

#include "message.h"
#include "version.h"
#include "defaults.h"
#include "options.h"
#include "git.h"

#define USAGE_STRING "Usage: jabs [OPTION [<argument>]] [OPTION2 ...] ... [<FILE> [<FILE2>] ...] [-- <ARG> ...] | \n\nRun without arguments or \"-i\" to use JaBS interactively.\n\nExample: jabs example.jbs\n"

const char *jabs_version(void) {
    if(git_populated()) {
        return git_describe();
    }
    return jabs_version_simple();
}

const char *jabs_version_simple(void) {
    return jabs_VERSION;
}

void usage(void) {
    fprintf(stderr, USAGE_STRING);
}

void greeting(int interactive) {
    jabs_message(MSG_IMPORTANT, "JaBS version %s. Copyright (C) 2021 - 2026 Jaakko Julin.\n", jabs_version()); /* These are printed when running non-interactively with just command line parameters */
    jabs_message(MSG_VERBOSE, "Compiled using JIBAL %s, current library version %s.\n", JIBAL_VERSION, jibal_version());
    jabs_message(MSG_INFO, "%s", COPYRIGHT_STRING);
    if(interactive) {
        jabs_message(MSG_INFO, "Welcome to interactive mode.\nType \"help\" for help or run \"jabs -h\" for command line help.\n\n");
    }
}

void read_options(cmdline_options *cmd_opt, int *argc, char *const **argv) {
    static struct option long_options[] = {
            {"help",        no_argument,       NULL, 'h'},
            {"version",     no_argument,       NULL, 'V'},
            {"interactive", no_argument,       NULL, 'i'},
            {"verbose",     optional_argument, NULL, 'v'},
            {"check",       no_argument,       NULL, 'c'},
            {"eval",        required_argument, NULL, 'e'},
            {NULL, 0,                          NULL, 0}
    };
    static const char *help_texts[] = {
            "Print this message (-h).",
            "Print version number (-V).",
            "Interactive mode (-i). If script file(s) are given, they will be run first.",
            "Increase verbosity (no argument) or set it (-v).",
            "Check script file(s) for errors without running them (-c).",
            "Run statements before the scripts, e.g. -e 'f = \"a.dat\"; th = 165deg' (-e, can be repeated).",
            NULL
    }; /* It is important to have the elements of this array correspond to the elements of the long_options[] array to avoid confusion. */
    while (1) {
        int option_index = 0;
        int c = getopt_long(*argc, *argv, "ihvVce:", long_options, &option_index);
        if (c == -1)
            break;
        switch (c) {
            case 'h':
                usage();
                fprintf(stderr, "\nThe following options (prefix with --) are supported: \n");
                struct option *o = long_options;
                const char **h = help_texts;
                while (o->name != NULL) {
                    fprintf(stderr, "  %14s  ", o->name);
                    if (*h != NULL) {
                        fprintf(stderr, "%s\n", *h);
                        h++;
                    } else {
                        fprintf(stderr, "\n");
                    }
                    o++;
                }
                fprintf(stderr, "\nArguments after \"--\" are taken with arg() in the script(s), e.g. jabs fit.jbs -- \"sample 1.dat\" 165deg\n");
                fprintf(stderr, "\nExample: jabs --verbose=2 example.jbs\n");
                exit(EXIT_SUCCESS);
            case 'V':
                printf("%s\n", jabs_version());
                exit(EXIT_SUCCESS);
            case 'v':
                if (optarg) {
                    cmd_opt->verbose = atoi(optarg);
                    if(cmd_opt->verbose < 0) {
                        cmd_opt->verbose = 0;
                    } else if(cmd_opt->verbose > MSG_ERROR) {
                        cmd_opt->verbose = MSG_ERROR;
                    }
                }
                else
                    cmd_opt->verbose++;
                break;
            case 'i':
                cmd_opt->interactive = TRUE;
                break;
            case 'c':
                cmd_opt->check = TRUE;
                break;
            case 'e':
                cmd_opt->evals = realloc(cmd_opt->evals, sizeof(char *) * (cmd_opt->n_evals + 1));
                cmd_opt->evals[cmd_opt->n_evals++] = optarg;
                break;
            default:
                usage();
                exit(EXIT_FAILURE);
        }
    }
    *argc -= optind;
    *argv += optind;
}

cmdline_options *cmdline_options_init(void) {
    cmdline_options *cmd_opt = malloc(sizeof(cmdline_options));
    memset(cmd_opt, 0, sizeof(cmdline_options)); /* Everything not listed below are zero or NULL by default */
    cmd_opt->verbose = JABS_DEFAULT_VERBOSITY;
    return cmd_opt;
}

void cmdline_options_free(cmdline_options *cmd_opt) {
    free(cmd_opt->evals);
    free(cmd_opt);
}
