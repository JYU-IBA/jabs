#include "jabsworker.h"
extern "C" {
#include "script.h"
#include "script_command.h"
#include "script_host.h"
#include "generic.h"
#include "message.h"
#include "defaults.h"
}

JabsWorker::JabsWorker(script_session *session, QObject *parent)
    : QObject(parent), session(session)
{
}

int JabsWorker::runLine(script_session *session, const QString &line)
{
    if(line.isEmpty()) {
        return SCRIPT_COMMAND_SUCCESS;
    }
    jabs_message(MSG_INFO, "%s%s\n", PROMPT, qPrintable(line));
    return script_execute_command(session, qPrintable(line));
}

void JabsWorker::statementCallback(void *user_data, const script_command *c, int line)
{
    (void) line;
    JabsWorker *worker = static_cast<JabsWorker *>(user_data);
    if(c && c->f == script_fit) {
        emit worker->statusMessage(QString("Running a fit."));
    } else if(c && c->f == script_simulate) {
        emit worker->statusMessage(QString("Running a simulation."));
    }
}

void JabsWorker::run(const QStringList &lines)
{
    QByteArray text = (lines.join('\n') + '\n').toUtf8(); /* Whole script is parsed before running, blocks may span lines */
    session->statement_callback = &JabsWorker::statementCallback;
    session->statement_callback_data = this;
    int echo_old = session->echo_depth_min;
    session->echo_depth_min = 1;
    script_exec_status st = script_interp_run_string(session->interp, text.constData(), (size_t)text.size(), NULL);
    session->echo_depth_min = echo_old;
    session->statement_callback = NULL;
    session->statement_callback_data = NULL;
    bool error = (st == SCRIPT_EXEC_ERROR || st == SCRIPT_EXEC_EXIT_ERROR);
    emit finished(error, error ? script_interp_error_line(session->interp) : lines.size());
}
