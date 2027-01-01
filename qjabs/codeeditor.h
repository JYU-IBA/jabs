/* Original copyright notice of codeeditor.h below, used
 * under the terms of the BSD license.
 *
 * Modifications by Jaakko Julin for JaBS. Modified version may be distributed
 * under the terms of the GPL (version 2 or later) provided that the terms of
 * the BSD license are also met. Note that the modified version may not be
 * distributed under the BSD license or Qt commercial license. */

/****************************************************************************
**
** Copyright (C) 2016 The Qt Company Ltd.
** Contact: https://www.qt.io/licensing/
**
** This file is part of the examples of the Qt Toolkit.
**
** $QT_BEGIN_LICENSE:BSD$
** Commercial License Usage
** Licensees holding valid commercial Qt licenses may use this file in
** accordance with the commercial license agreement provided with the
** Software or, alternatively, in accordance with the terms contained in
** a written agreement between you and The Qt Company. For licensing terms
** and conditions see https://www.qt.io/terms-conditions. For further
** information use the contact form at https://www.qt.io/contact-us.
**
** BSD License Usage
** Alternatively, you may use this file under the terms of the BSD license
** as follows:
**
** "Redistribution and use in source and binary forms, with or without
** modification, are permitted provided that the following conditions are
** met:
**   * Redistributions of source code must retain the above copyright
**     notice, this list of conditions and the following disclaimer.
**   * Redistributions in binary form must reproduce the above copyright
**     notice, this list of conditions and the following disclaimer in
**     the documentation and/or other materials provided with the
**     distribution.
**   * Neither the name of The Qt Company Ltd nor the names of its
**     contributors may be used to endorse or promote products derived
**     from this software without specific prior written permission.
**
**
** THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
** "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
** LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
** A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
** OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
** SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
** LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
** DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
** THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
** (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
** OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE."
**
** $QT_END_LICENSE$
**
****************************************************************************/

#ifndef CODEEDITOR_H
#define CODEEDITOR_H

#include <QPlainTextEdit>
#include <QVector>
#include <functional>

QT_BEGIN_NAMESPACE
class QPaintEvent;
class QResizeEvent;
class QSize;
class QWidget;
class QCompleter;
class QStringListModel;
class QMimeData;
class QTimer;
QT_END_NAMESPACE

class LineNumberArea;

struct EditorDiagnostic {
    enum Severity {Error, Warning, Note};
    int line; /* 0-based */
    int start;
    int length;
    Severity severity;
    QString message;
};

struct EditorCompletion {
    struct Item {
        QString text;
        QString suffix; /* Added when the item is chosen, e.g. space or closing quote */
    };
    int start = 0; /* Items replace text from here to the cursor */
    QVector<Item> items;
};

//![codeeditordefinition]

class CodeEditor : public QPlainTextEdit
{
    Q_OBJECT

public:
    CodeEditor(QWidget *parent = nullptr);

    void lineNumberAreaPaintEvent(QPaintEvent *event);
    int lineNumberAreaWidth();
    QString lineNumberAreaToolTip(const QPoint &pos) const;
    void setDiagnostics(const QVector<EditorDiagnostic> &diagnostics); /* Underlined, marked next to line numbers and shown as tooltips */
    void setDiagnosticColors(const QColor &error, const QColor &warning);
    void setCompletionProvider(std::function<EditorCompletion(int position)> provider); /* Tab (after text) and Ctrl+Space */
    void setBriefHelpProvider(std::function<QString(int position)> provider); /* F1, and after typing stops: help at the cursor as a tooltip, empty if none */
    void setSingleLine(bool single); /* A command line: one line without line numbers, Enter emits returnPressed(), Up and Down browse history */
    void historyAdd(const QString &line);

signals:
    void returnPressed();

protected:
    void resizeEvent(QResizeEvent *event) override;
    void keyPressEvent(QKeyEvent *event) override;
    void keyReleaseEvent(QKeyEvent *event) override;
    bool viewportEvent(QEvent *event) override;
    void changeEvent(QEvent *event) override;
    void insertFromMimeData(const QMimeData *source) override;

private slots:
    void updateLineNumberAreaWidth(int newBlockCount);
    void updateLineNumberArea(const QRect &rect, int dy);
    void insertCompletion(const QString &text);

private:
    QString lineDiagnostics(int line) const;
    int markerWidth() const;
    void updateDiagnosticSelections();
    void complete();
    void updateCompletion();
    void showCompletionPopup();
    void insertCompletionItem(const EditorCompletion::Item &item);
    void heightFit();
    void historyShow(int index);
    void briefHelpShow();
    std::function<QString(int)> briefHelpProvider;
    QTimer *briefHelpTimer;
    bool singleLine = false;
    QStringList history;
    int historyIndex = 0; /* history.size(): the line being written */
    QString historyDraft; /* The line being written while browsing */
    std::function<EditorCompletion(int)> completionProvider;
    QCompleter *completer;
    QStringListModel *completionModel;
    EditorCompletion completion;
    QWidget *lineNumberArea;
    QVector<EditorDiagnostic> diagnostics;
    QColor errorColor;
    QColor warningColor;
};

//![codeeditordefinition]
//![extraarea]

class LineNumberArea : public QWidget
{
public:
    LineNumberArea(CodeEditor *editor) : QWidget(editor), codeEditor(editor)
    {}

    QSize sizeHint() const override
    {
        return QSize(codeEditor->lineNumberAreaWidth(), 0);
    }

protected:
    void paintEvent(QPaintEvent *event) override
    {
        codeEditor->lineNumberAreaPaintEvent(event);
    }
    bool event(QEvent *event) override;

private:
    CodeEditor *codeEditor;
};

//![extraarea]

#endif
