/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#include "helpbrowser.h"
#include <cstring>
#include <QTreeWidget>
#include <QTextBrowser>
#include <QLineEdit>
#include <QSplitter>
#include <QVBoxLayout>
#include <QRegularExpression>
#include <QUrl>
#include <QVector>
#include <QByteArray>
extern "C" {
#include "script_command.h"
#include "script/interp.h"
}

QString helpText(const script_session *session, const QStringList &words)
{
    if(!session) {
        return QString();
    }
    QVector<QByteArray> utf8;
    QVector<const char *> argv;
    for(const QString &w : words) {
        utf8.append(w.toUtf8());
    }
    for(const QByteArray &b : utf8) {
        argv.append(b.constData());
    }
    char *text = script_help_text(session, argv.constData(), (size_t)qMin((qsizetype)argv.size(), (qsizetype)SCRIPT_HELP_WORDS_MAX));
    QString out = QString::fromUtf8(text);
    free(text);
    return out;
}

HelpBrowser::HelpBrowser(QWidget *parent) : QWidget(parent, Qt::Window), session(nullptr)
{
    setWindowTitle(tr("JaBS Help"));
    filter = new QLineEdit(this);
    filter->setPlaceholderText(tr("Filter"));
    filter->setClearButtonEnabled(true);
    tree = new QTreeWidget(this);
    tree->setHeaderHidden(true);
    text = new QTextBrowser(this);
    text->setOpenLinks(false);
    text->setLineWrapMode(QTextEdit::NoWrap); /* Help is formatted to 100 columns */
    QWidget *left = new QWidget(this);
    QVBoxLayout *leftLayout = new QVBoxLayout(left);
    leftLayout->setContentsMargins(0, 0, 0, 0);
    leftLayout->addWidget(filter);
    leftLayout->addWidget(tree);
    QSplitter *splitter = new QSplitter(this);
    splitter->addWidget(left);
    splitter->addWidget(text);
    splitter->setStretchFactor(1, 1);
    splitter->setSizes({250, 750});
    QVBoxLayout *layout = new QVBoxLayout(this);
    layout->addWidget(splitter);
    resize(1050, 650);
    connect(tree, &QTreeWidget::currentItemChanged, this, [this](QTreeWidgetItem *item) {itemChosen(item);});
    connect(filter, &QLineEdit::textChanged, this, &HelpBrowser::filterChanged);
    connect(text, &QTextBrowser::anchorClicked, this, &HelpBrowser::linkOpen);
}

void HelpBrowser::setSession(const script_session *session)
{
    HelpBrowser::session = session;
    populate();
}

void HelpBrowser::setTextFont(const QFont &font)
{
    text->setFont(font);
}

void HelpBrowser::commandsAdd(QTreeWidgetItem *parent, const script_command *commands, const QStringList &path, int depth)
{
    for(const script_command *c = commands; c && depth < 4; c = c->next) {
        QStringList words = path;
        words << QString::fromUtf8(c->name);
        QTreeWidgetItem *item = new QTreeWidgetItem(parent, {QString::fromUtf8(c->name)});
        item->setData(0, Qt::UserRole, words);
        if(c->help_text) {
            item->setToolTip(0, QString::fromUtf8(c->help_text));
        }
        commandsAdd(item, c->subcommands, words, depth + 1);
    }
}

void HelpBrowser::populate()
{
    tree->clear();
    if(!session) {
        return;
    }
    QTreeWidgetItem *topics = new QTreeWidgetItem(tree, {tr("Topics")});
    const char *name;
    for(size_t i = 0; (name = script_help_topic_name(i)); i++) {
        if(strcmp(name, "syntax") == 0 || strcmp(name, "functions") == 0) { /* Items of their own */
            continue;
        }
        QTreeWidgetItem *item = new QTreeWidgetItem(topics, {QString::fromUtf8(name)});
        item->setData(0, Qt::UserRole, QStringList(QString::fromUtf8(name)));
    }
    QTreeWidgetItem *syntax = new QTreeWidgetItem(tree, {tr("Syntax")});
    syntax->setData(0, Qt::UserRole, QStringList("syntax"));
    for(size_t i = 0; (name = script_help_syntax_section_name(i)); i++) {
        QTreeWidgetItem *item = new QTreeWidgetItem(syntax, {QString::fromUtf8(name)});
        item->setData(0, Qt::UserRole, QStringList({"syntax", QString::fromUtf8(name)}));
    }
    QTreeWidgetItem *commands = new QTreeWidgetItem(tree, {tr("Commands")});
    commandsAdd(commands, session->commands, QStringList(), 0);
    QTreeWidgetItem *functions = new QTreeWidgetItem(tree, {tr("Functions")});
    functions->setData(0, Qt::UserRole, QStringList("functions"));
    QTreeWidgetItem *user = new QTreeWidgetItem(tree, {tr("User functions")});
    script_function_info *funcs;
    size_t n = script_interp_functions(session->interp, &funcs);
    for(size_t i = 0; i < n; i++) {
        QTreeWidgetItem *item = new QTreeWidgetItem(funcs[i].user ? user : functions, {QString::fromUtf8(funcs[i].usage)});
        item->setData(0, Qt::UserRole, QStringList(QString::fromUtf8(funcs[i].name)));
        item->setToolTip(0, QString::fromUtf8(funcs[i].help));
    }
    free(funcs);
    if(!user->childCount()) {
        delete user;
    }
    topics->setExpanded(true);
    filterChanged(filter->text());
}

void HelpBrowser::itemChosen(QTreeWidgetItem *item)
{
    if(!item) {
        return;
    }
    const QStringList words = item->data(0, Qt::UserRole).toStringList();
    if(words.isEmpty()) {
        return;
    }
    QString html = helpText(session, words).toHtmlEscaped();
    static const QRegularExpression link("&quot;help ([A-Za-z_0-9 ]+)&quot;"); /* "help set detector" is a link */
    html.replace(link, "&quot;<a href=\"help:\\1\">help \\1</a>&quot;");
    text->setHtml("<pre>" + html + "</pre>");
}

void HelpBrowser::linkOpen(const QUrl &url)
{
    if(url.scheme() == "help") {
        helpShow(url.path().split(' ', Qt::SkipEmptyParts));
    }
}

static QTreeWidgetItem *itemFind(QTreeWidgetItem *item, const QStringList &words)
{
    if(item->data(0, Qt::UserRole).toStringList() == words) {
        return item;
    }
    for(int i = 0; i < item->childCount(); i++) {
        QTreeWidgetItem *found = itemFind(item->child(i), words);
        if(found) {
            return found;
        }
    }
    return nullptr;
}

void HelpBrowser::helpShow(const QStringList &words)
{
    if(session && tree->topLevelItemCount() == 0) {
        populate();
    }
    for(int i = 0; i < tree->topLevelItemCount(); i++) {
        QTreeWidgetItem *found = itemFind(tree->topLevelItem(i), words);
        if(found) {
            filter->clear();
            tree->setCurrentItem(found); /* Shows it */
            tree->scrollToItem(found);
            return;
        }
    }
    QString html = helpText(session, words).toHtmlEscaped(); /* Not in the tree, e.g. "help sin()" */
    text->setHtml("<pre>" + html + "</pre>");
}

static bool itemFilter(QTreeWidgetItem *item, const QString &text) /* Visible if it or a child matches */
{
    bool visible = text.isEmpty() || item->text(0).contains(text, Qt::CaseInsensitive);
    bool child = false;
    for(int i = 0; i < item->childCount(); i++) {
        child = itemFilter(item->child(i), visible && !item->parent() ? QString() : text) || child;
    }
    if(!text.isEmpty() && child) {
        item->setExpanded(true);
    }
    item->setHidden(!visible && !child);
    return visible || child;
}

void HelpBrowser::filterChanged(const QString &text)
{
    for(int i = 0; i < tree->topLevelItemCount(); i++) {
        itemFilter(tree->topLevelItem(i), text);
    }
}
