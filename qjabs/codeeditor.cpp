/* Original copyright notice of codeeditor.cpp below, used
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

#include "codeeditor.h"

#include <QPainter>
#include <QTextBlock>
#include <QPalette>
#include <QHelpEvent>
#include <QToolTip>
#include <QCompleter>
#include <QStringListModel>
#include <QAbstractItemView>
#include <QScrollBar>
#include <QKeyEvent>
#include <QMimeData>
#include <QTimer>


CodeEditor::CodeEditor(QWidget *parent) : QPlainTextEdit(parent), errorColor(Qt::red), warningColor(QColor(0xbf, 0x88, 0x03))
{
    lineNumberArea = new LineNumberArea(this);
    completionModel = new QStringListModel(this);
    completer = new QCompleter(completionModel, this);
    completer->setWidget(this);
    completer->setCompletionMode(QCompleter::UnfilteredPopupCompletion); /* Items are already filtered */
    connect(completer, qOverload<const QString &>(&QCompleter::activated), this, &CodeEditor::insertCompletion);

    briefHelpTimer = new QTimer(this);
    briefHelpTimer->setSingleShot(true);
    briefHelpTimer->setInterval(2000);
    connect(briefHelpTimer, &QTimer::timeout, this, [this]() {
        if(hasFocus() && !completer->popup()->isVisible()) {
            briefHelpShow();
        }
    });

    connect(this, &CodeEditor::blockCountChanged, this, &CodeEditor::updateLineNumberAreaWidth);
    connect(this, &CodeEditor::updateRequest, this, &CodeEditor::updateLineNumberArea);
    updateLineNumberAreaWidth(0);
    setWordWrapMode(QTextOption::WrapAnywhere);
}

int CodeEditor::lineNumberAreaWidth()
{
    int digits = 1;
    int max = qMax(10, blockCount());
    while (max >= 10) {
        max /= 10;
        ++digits;
    }

    int space = 3 + fontMetrics().horizontalAdvance(QLatin1Char('9')) * digits + markerWidth();
    return space;
}


void CodeEditor::updateLineNumberAreaWidth(int /* newBlockCount */)
{
    setViewportMargins(singleLine ? 0 : lineNumberAreaWidth(), 0, 0, 0);
}

void CodeEditor::setSingleLine(bool single)
{
    singleLine = single;
    lineNumberArea->setVisible(!single);
    setWordWrapMode(single ? QTextOption::NoWrap : QTextOption::WrapAnywhere);
    setVerticalScrollBarPolicy(single ? Qt::ScrollBarAlwaysOff : Qt::ScrollBarAsNeeded);
    setHorizontalScrollBarPolicy(single ? Qt::ScrollBarAlwaysOff : Qt::ScrollBarAsNeeded);
    setTabChangesFocus(false);
    updateLineNumberAreaWidth(0);
    heightFit();
}

void CodeEditor::heightFit()
{
    if(!singleLine) {
        setMinimumHeight(0);
        setMaximumHeight(QWIDGETSIZE_MAX);
        return;
    }
    int h = fontMetrics().lineSpacing() + 2 * (int)document()->documentMargin() + 2 * frameWidth();
    setFixedHeight(h);
}

void CodeEditor::changeEvent(QEvent *event)
{
    QPlainTextEdit::changeEvent(event);
    if(event->type() == QEvent::FontChange) {
        heightFit();
    }
}

void CodeEditor::insertFromMimeData(const QMimeData *source)
{
    if(singleLine && source->hasText()) { /* Lines of pasted text are joined */
        QString text = source->text();
        text.replace("\r\n", " ").replace('\n', ' ').replace('\r', ' ');
        textCursor().insertText(text);
        return;
    }
    QPlainTextEdit::insertFromMimeData(source);
}

void CodeEditor::historyAdd(const QString &line)
{
    if(!line.trimmed().isEmpty() && (history.isEmpty() || history.last() != line)) {
        history.append(line);
    }
    historyIndex = history.size();
    historyDraft.clear();
}

void CodeEditor::historyShow(int index)
{
    if(index < 0 || index > history.size() || index == historyIndex) {
        return;
    }
    if(historyIndex == history.size()) {
        historyDraft = toPlainText();
    }
    historyIndex = index;
    setPlainText(index == history.size() ? historyDraft : history[index]);
    moveCursor(QTextCursor::End);
}

void CodeEditor::updateLineNumberArea(const QRect &rect, int dy)
{
    if (dy)
        lineNumberArea->scroll(0, dy);
    else
        lineNumberArea->update(0, rect.y(), lineNumberArea->width(), rect.height());

    if (rect.contains(viewport()->rect()))
        updateLineNumberAreaWidth(0);
}

void CodeEditor::resizeEvent(QResizeEvent *e)
{
    QPlainTextEdit::resizeEvent(e);

    QRect cr = contentsRect();
    lineNumberArea->setGeometry(QRect(cr.left(), cr.top(), lineNumberAreaWidth(), cr.height()));
}

void CodeEditor::lineNumberAreaPaintEvent(QPaintEvent *event)
{
    QPainter painter(lineNumberArea);
    painter.fillRect(event->rect(), this->palette().button());

    QTextBlock block = firstVisibleBlock();
    int blockNumber = block.blockNumber();
    int top = qRound(blockBoundingGeometry(block).translated(contentOffset()).top());
    int bottom = top + qRound(blockBoundingRect(block).height());

    while (block.isValid() && top <= event->rect().bottom()) {
        if (block.isVisible() && bottom >= event->rect().top()) {
            QString number = QString::number(blockNumber + 1);
            QBrush perkele = this->palette().buttonText();
            painter.setPen(perkele.color());
            painter.drawText(0, top, lineNumberArea->width() - 1, fontMetrics().height(),
                             Qt::AlignRight, number);
            int severity = EditorDiagnostic::Note;
            for(const EditorDiagnostic &d : diagnostics) {
                if(d.line == blockNumber && d.severity < severity) {
                    severity = d.severity;
                }
            }
            if(severity != EditorDiagnostic::Note) {
                const int r = markerWidth() / 2 - 1;
                painter.save();
                painter.setRenderHint(QPainter::Antialiasing);
                painter.setPen(Qt::NoPen);
                painter.setBrush(severity == EditorDiagnostic::Error ? errorColor : warningColor);
                painter.drawEllipse(QPoint(r + 2, top + fontMetrics().height() / 2), r, r);
                painter.restore();
            }
        }

        block = block.next();
        top = bottom;
        bottom = top + qRound(blockBoundingRect(block).height());
        ++blockNumber;
    }
}


int CodeEditor::markerWidth() const
{
    return fontMetrics().height() / 2 + 4;
}

void CodeEditor::setDiagnostics(const QVector<EditorDiagnostic> &diagnostics)
{
    CodeEditor::diagnostics = diagnostics;
    updateDiagnosticSelections();
    lineNumberArea->update();
}

void CodeEditor::setDiagnosticColors(const QColor &error, const QColor &warning)
{
    errorColor = error;
    warningColor = warning;
    updateDiagnosticSelections();
    lineNumberArea->update();
}

void CodeEditor::updateDiagnosticSelections()
{
    QList<QTextEdit::ExtraSelection> selections;
    for(const EditorDiagnostic &d : diagnostics) {
        if(d.severity == EditorDiagnostic::Note) {
            continue;
        }
        QTextBlock block = document()->findBlockByNumber(d.line);
        if(!block.isValid() || block.length() <= 1) {
            continue;
        }
        int start = qMin(d.start, block.length() - 2);
        int length = qMax(1, qMin(d.length, block.length() - 1 - start)); /* Missing arguments are marked on the last character */
        QTextEdit::ExtraSelection sel;
        sel.cursor = QTextCursor(document());
        sel.cursor.setPosition(block.position() + start);
        sel.cursor.setPosition(block.position() + start + length, QTextCursor::KeepAnchor);
        sel.format.setUnderlineStyle(QTextCharFormat::WaveUnderline);
        sel.format.setUnderlineColor(d.severity == EditorDiagnostic::Error ? errorColor : warningColor);
        selections.append(sel);
    }
    setExtraSelections(selections);
}

QString CodeEditor::lineDiagnostics(int line) const
{
    QStringList messages;
    for(const EditorDiagnostic &d : diagnostics) {
        if(d.line != line) {
            continue;
        }
        static const char *prefix[] = {"Error", "Warning", "Note"};
        QString text = d.message.toHtmlEscaped().replace("\n    ", "<br>&nbsp;&nbsp;&nbsp;&nbsp;").replace("\n", "<br>"); /* Long lists are on indented lines */
        messages.append(QString("<b>%1:</b> %2").arg(prefix[d.severity], text));
    }
    return messages.join("<br>");
}

QString CodeEditor::lineNumberAreaToolTip(const QPoint &pos) const
{
    QTextBlock block = firstVisibleBlock();
    int top = qRound(blockBoundingGeometry(block).translated(contentOffset()).top());
    while(block.isValid()) {
        int bottom = top + qRound(blockBoundingRect(block).height());
        if(pos.y() >= top && pos.y() < bottom) {
            return lineDiagnostics(block.blockNumber());
        }
        if(top > pos.y()) {
            break;
        }
        block = block.next();
        top = bottom;
    }
    return QString();
}

bool CodeEditor::viewportEvent(QEvent *event)
{
    if(event->type() == QEvent::ToolTip) {
        QHelpEvent *help = static_cast<QHelpEvent *>(event);
        QTextCursor cursor = cursorForPosition(help->pos());
        const int line = cursor.blockNumber();
        const int col = cursor.positionInBlock();
        bool hit = false;
        for(const EditorDiagnostic &d : diagnostics) {
            if(d.line == line && d.severity != EditorDiagnostic::Note && col >= d.start - 1 && col <= d.start + qMax(d.length, 1)) {
                hit = true;
                break;
            }
        }
        if(hit) {
            QToolTip::showText(help->globalPos(), lineDiagnostics(line), viewport());
        } else {
            QToolTip::hideText();
            event->ignore();
        }
        return true;
    }
    return QPlainTextEdit::viewportEvent(event);
}

bool LineNumberArea::event(QEvent *event)
{
    if(event->type() == QEvent::ToolTip) {
        QHelpEvent *help = static_cast<QHelpEvent *>(event);
        QString text = codeEditor->lineNumberAreaToolTip(help->pos());
        if(text.isEmpty()) {
            QToolTip::hideText();
        } else {
            QToolTip::showText(help->globalPos(), text, this);
        }
        return true;
    }
    return QWidget::event(event);
}

void CodeEditor::setCompletionProvider(std::function<EditorCompletion(int)> provider)
{
    completionProvider = provider;
}

void CodeEditor::setBriefHelpProvider(std::function<QString(int)> provider)
{
    briefHelpProvider = provider;
}

void CodeEditor::keyReleaseEvent(QKeyEvent *event)
{
    QPlainTextEdit::keyReleaseEvent(event);
    if(event->key() == Qt::Key_F1 && event->modifiers() == Qt::NoModifier && !event->isAutoRepeat()) {
        briefHelpShow();
    }
}

void CodeEditor::briefHelpShow()
{
    if(!briefHelpProvider) {
        return;
    }
    const QString text = briefHelpProvider(textCursor().position());
    if(text.isEmpty()) {
        QToolTip::hideText();
        return;
    }
    QRect r = cursorRect();
    QToolTip::showText(viewport()->mapToGlobal(r.bottomLeft()), "<pre>" + text.toHtmlEscaped() + "</pre>", viewport());
}

void CodeEditor::keyPressEvent(QKeyEvent *event)
{
    briefHelpTimer->stop();
    QToolTip::hideText(); /* Brief help disappears when typing goes on */
    const int revision = document()->revision();
    bool popup = completer->popup()->isVisible();
    if(popup) {
        switch(event->key()) {
            case Qt::Key_Enter:
            case Qt::Key_Return:
            case Qt::Key_Escape:
            case Qt::Key_Tab:
            case Qt::Key_Backtab:
                event->ignore(); /* Completer handles these */
                return;
            default:
                break;
        }
    }
    if(singleLine) {
        switch(event->key()) {
            case Qt::Key_Enter:
            case Qt::Key_Return:
                emit returnPressed();
                return;
            case Qt::Key_Up:
                historyShow(historyIndex - 1);
                return;
            case Qt::Key_Down:
                historyShow(historyIndex + 1);
                return;
            default:
                break;
        }
    }
    if(event->key() == Qt::Key_F1 && event->modifiers() == Qt::NoModifier) {
        return; /* Shown on release: a tooltip hides when a key is released */
    }
    bool ctrlSpace = event->key() == Qt::Key_Space && (event->modifiers() & (Qt::ControlModifier | Qt::MetaModifier));
    if(ctrlSpace || (event->key() == Qt::Key_Tab && event->modifiers() == Qt::NoModifier && !textCursor().hasSelection())) {
        QTextCursor tc = textCursor();
        QString before = tc.block().text().left(tc.positionInBlock());
        if(ctrlSpace || !before.trimmed().isEmpty() || singleLine) {
            complete();
            return;
        }
        tc.insertText(QString(4 - before.size() % 4, ' ')); /* Tab at the beginning of a line indents with spaces */
        return;
    }
    QPlainTextEdit::keyPressEvent(event);
    if(popup) {
        updateCompletion();
    }
    if(document()->revision() != revision) { /* Typed: brief help when typing stops */
        briefHelpTimer->start();
    }
}

void CodeEditor::complete()
{
    if(!completionProvider || isReadOnly()) {
        return;
    }
    completion = completionProvider(textCursor().position());
    if(completion.items.isEmpty()) {
        completer->popup()->hide();
        return;
    }
    if(completion.items.size() == 1) {
        insertCompletionItem(completion.items.first());
        return;
    }
    int pos = textCursor().position();
    QString typed = document()->toPlainText().mid(completion.start, pos - completion.start);
    QString common = completion.items.first().text;
    for(const auto &item : completion.items) {
        int k = 0;
        while(k < common.size() && k < item.text.size() && common[k] == item.text[k]) {
            k++;
        }
        common.truncate(k);
    }
    if(common.size() > typed.size() && common.startsWith(typed)) {
        QTextCursor tc = textCursor();
        tc.setPosition(completion.start);
        tc.setPosition(pos, QTextCursor::KeepAnchor);
        tc.insertText(common);
        setTextCursor(tc);
    }
    showCompletionPopup();
}

void CodeEditor::updateCompletion() /* Text or cursor changed while the popup is shown */
{
    completion = completionProvider ? completionProvider(textCursor().position()) : EditorCompletion();
    if(completion.items.isEmpty()) {
        completer->popup()->hide();
        return;
    }
    showCompletionPopup();
}

void CodeEditor::showCompletionPopup()
{
    QStringList list;
    for(const auto &item : completion.items) {
        list << item.text;
    }
    completionModel->setStringList(list);
    completer->setCompletionPrefix(QString());
    QAbstractItemView *popup = completer->popup();
    popup->setFont(font());
    popup->setCurrentIndex(completionModel->index(0, 0));
    QTextCursor tc = textCursor();
    tc.setPosition(completion.start);
    QRect r = cursorRect(tc);
    r.setWidth(popup->sizeHintForColumn(0) + popup->verticalScrollBar()->sizeHint().width());
    completer->complete(r);
}

void CodeEditor::insertCompletion(const QString &text)
{
    for(const auto &item : completion.items) {
        if(item.text == text) {
            insertCompletionItem(item);
            return;
        }
    }
}

void CodeEditor::insertCompletionItem(const EditorCompletion::Item &item)
{
    QTextCursor tc = textCursor();
    int pos = tc.position();
    if(completion.start > pos) {
        return;
    }
    QString suffix = item.suffix;
    QString text = document()->toPlainText();
    if(!suffix.isEmpty() && pos < text.size() && (text[pos] == suffix[0] || (suffix[0] == ' ' && text[pos].isSpace()))) {
        suffix.clear(); /* Already there */
    }
    tc.setPosition(completion.start);
    tc.setPosition(pos, QTextCursor::KeepAnchor);
    tc.insertText(item.text + suffix);
    setTextCursor(tc);
    completer->popup()->hide();
}
