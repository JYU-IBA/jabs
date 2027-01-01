/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */


#ifndef JABS_SCRIPT_COMMAND_H
#define JABS_SCRIPT_COMMAND_H

#include "script_generic.h"

#ifdef __cplusplus
extern "C" {
#endif

const char *script_command_status_to_string(script_command_status status);

script_command *script_command_new(const char *name, const char *help_text, script_command_fn f, const struct script_argdef *args);
void script_command_free(script_command *c);
void script_commands_free(script_command *head);

script_command *script_command_list_find_tail(script_command *head);
script_command *script_command_list_merge(script_command *left, script_command *right);
script_command *script_command_list_merge_sort(script_command *head); /* Sorts in alphabetical order by command name. Does not sort subcommands. */
script_command *script_command_list_append(script_command *head, script_command *cmd);
void script_command_list_add_command(script_command **head, script_command *c_new);
script_command *script_commands_create(script_session *s);
script_command *script_commands_sort_all(script_command *head); /* Sorts all commands (tree) */
void script_commands_help(char **out, const script_command *commands); /* Appends names and help to *out */
void script_print_command_tree(const script_command *commands);
script_command_status script_execute_command(script_session *s, const char *cmd);
const script_command *script_command_find(const script_command *commands, const char *cmd_string); /* Exact or unique prefix */

/* Commands. Arguments are bound to the spec of the command (script_command.args). */
script_command_status script_simulate(script_session *s, struct script_args *a);
script_command_status script_fit(script_session *s, struct script_args *a);
script_command_status script_save_simulation(script_session *s, struct script_args *a);
script_command_status script_save_spectra(script_session *s, struct script_args *a);
script_command_status script_save_sample(script_session *s, struct script_args *a);
script_command_status script_save_calibrations(script_session *s, struct script_args *a);
script_command_status script_remove_reaction(script_session *s, struct script_args *a);
script_command_status script_roi(script_session *s, struct script_args *a);
script_command_status script_exit(script_session *s, struct script_args *a);
script_command_status script_set_prop(script_session *s, struct script_args *a);
script_command_status script_enable_prop(script_session *s, struct script_args *a);
script_command_status script_disable_prop(script_session *s, struct script_args *a);
script_command_status script_show_prop(script_session *s, struct script_args *a);
script_command_status script_set_charge(script_session *s, struct script_args *a);
script_command_status script_show_members(script_session *s, struct script_args *a);
script_command_status script_show_user(script_session *s, struct script_args *a);
script_command_status script_load_script(script_session *s, struct script_args *a);
script_command_status script_load_sample(script_session *s, struct script_args *a);
script_command_status script_load_experimental(script_session *s, struct script_args *a);
script_command_status script_load_reference(script_session *s, struct script_args *a);
script_command_status script_load_reaction(script_session *s, struct script_args *a);
script_command_status script_load_roughness(script_session *s, struct script_args *a);
script_command_status script_reset_reactions(script_session *s, struct script_args *a);
script_command_status script_reset_detectors(script_session *s, struct script_args *a);
script_command_status script_reset_fit(script_session *s, struct script_args *a);
script_command_status script_reset_fit_ranges(script_session *s, struct script_args *a);
script_command_status script_reset_sample(script_session *s, struct script_args *a);
script_command_status script_reset_stopping(script_session *s, struct script_args *a);
script_command_status script_reset_experimental(script_session *s, struct script_args *a);
script_command_status script_reset_reference(script_session *s, struct script_args *a);
script_command_status script_reset(script_session *s, struct script_args *a);
script_command_status script_show_sample(script_session *s, struct script_args *a);
script_command_status script_show_sample_profile(script_session *s, struct script_args *a);
script_command_status script_show_simulation(script_session *s, struct script_args *a);
script_command_status script_show_stopping(script_session *s, struct script_args *a);
script_command_status script_show_fit(script_session *s, struct script_args *a);
script_command_status script_show_fit_variables(script_session *s, struct script_args *a);
script_command_status script_show_fit_ranges(script_session *s, struct script_args *a);
script_command_status script_show_fit_correlation(script_session *s, struct script_args *a);
script_command_status script_show_aperture(script_session *s, struct script_args *a);
script_command_status script_show_calc_params(script_session *s, struct script_args *a);
script_command_status script_show_detector(script_session *s, struct script_args *a);
script_command_status script_show_reaction(script_session *s, struct script_args *a);
script_command_status script_show_reactions(script_session *s, struct script_args *a);
script_command_status script_set_ion(script_session *s, struct script_args *a);
script_command_status script_set_channeling_yield(script_session *s, struct script_args *a);
script_command_status script_set_channeling_slope(script_session *s, struct script_args *a);
script_command_status script_set_aperture(script_session *s, struct script_args *a);
script_command_status script_set_detector(script_session *s, struct script_args *a);
script_command_status script_set_sample(script_session *s, struct script_args *a);
script_command_status script_set_stopping(script_session *s, struct script_args *a);
script_command_status script_set_verbosity(script_session *s, struct script_args *a);
script_command_status script_test_reference(script_session *s, struct script_args *a);
script_command_status script_test_roi(script_session *s, struct script_args *a);
script_command_status script_split_sample_elements(script_session *s, struct script_args *a);
script_command_status script_merge_sample_elements(script_session *s, struct script_args *a);
script_command_status script_add_reaction(script_session *s, struct script_args *a);
script_command_status script_add_sample_layer(script_session *s, struct script_args *a);
script_command_status script_add_reactions(script_session *s, struct script_args *a);
script_command_status script_add_detector_default(script_session *s, struct script_args *a);
script_command_status script_add_fit_range(script_session *s, struct script_args *a);
script_command_status script_help(script_session *s, struct script_args *a);
const char *script_help_topic_name(size_t i); /* NULL after the last topic */
#define SCRIPT_HELP_WORDS_MAX 8
size_t script_help_words_at(const script_session *s, const char *text, size_t len, size_t cursor, char ***words); /* Words for script_help_text() at cursor (byte offset) of text: the command (e.g. "set", "detector"), the function called or "syntax" for a keyword, else "help". Caller frees the words and the array. */
char *script_help_brief(const script_session *s, const char *text, size_t len, size_t cursor); /* A few lines on the command, key of a command or function at cursor, NULL if nothing specific. Caller frees. */
const char *script_help_syntax_section_name(size_t i); /* Sections of help syntax, NULL after the last */
const char *script_help_syntax_section_of(const char *keyword); /* Section of help syntax on a keyword */
char *script_help_text(const script_session *s, const char * const *words, size_t n); /* What "help words" prints: a topic, a command (e.g. "set", "detector") or a function. Caller frees. */
script_command_status script_help_version(script_session *s, struct script_args *a);
script_command_status script_help_commands(script_session *s, struct script_args *a);
script_command_status script_cwd(script_session *s, struct script_args *a);
script_command_status script_cd(script_session *s, struct script_args *a);
script_command_status script_idf2jbs(script_session *s, struct script_args *a);
script_command_status script_kinematics(script_session *s, struct script_args *a);
#ifdef JABS_PLUGINS
script_command_status script_identify_plugin(script_session *s, struct script_args *a);
script_command_status script_load_reaction_plugin(script_session *s, struct script_args *a);
#endif
#ifdef __cplusplus
}
#endif
#endif //JABS_SCRIPT_COMMAND_H
