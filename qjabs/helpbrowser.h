/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef HELPBROWSER_H
#define HELPBROWSER_H

#include <QWidget>
#include <QStringList>
extern "C" {
#include "script_generic.h"
}

QT_BEGIN_NAMESPACE
class QTreeWidget;
class QTreeWidgetItem;
class QTextBrowser;
class QLineEdit;
QT_END_NAMESPACE

QString helpText(const script_session *session, const QStringList &words); /* As "help words" prints it */

/* Topics, commands and functions in a tree, help of the chosen one as "help" prints it. Links to other topics ("help syntax") can be followed. */
class HelpBrowser : public QWidget
{
    Q_OBJECT

public:
    HelpBrowser(QWidget *parent = nullptr);
    void setSession(const script_session *session);
    void setTextFont(const QFont &font);
    void helpShow(const QStringList &words); /* E.g. {"set", "detector"}, also selects it in the tree */

private slots:
    void itemChosen(QTreeWidgetItem *item);
    void filterChanged(const QString &text);
    void linkOpen(const QUrl &url);

private:
    void populate();
    void commandsAdd(QTreeWidgetItem *parent, const struct script_command *commands, const QStringList &path, int depth);
    const script_session *session;
    QTreeWidget *tree;
    QTextBrowser *text;
    QLineEdit *filter;
    QStringList history;
};

#endif // HELPBROWSER_H
