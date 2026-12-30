/* Original copyright notice of highlighter.cpp below, used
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

#include <algorithm>
#include "highlighter.h"

static QVector<int> byteToChar(const QString &line) /* Character index of each byte of UTF-8 (and of the end) */
{
    QVector<int> map;
    map.reserve(line.size() + 1);
    for(int i = 0; i < line.size();) {
        char32_t cp = line[i].unicode();
        int n_chars = 1;
        if(line[i].isHighSurrogate() && i + 1 < line.size() && line[i + 1].isLowSurrogate()) {
            cp = QChar::surrogateToUcs4(line[i], line[i + 1]);
            n_chars = 2;
        }
        int n_bytes = cp < 0x80 ? 1 : (cp < 0x800 ? 2 : (cp < 0x10000 ? 3 : 4));
        for(int k = 0; k < n_bytes; k++) {
            map.append(i);
        }
        i += n_chars;
    }
    map.append(line.size());
    return map;
}

Highlighter::Highlighter(QTextDocument *parent)
    : QSyntaxHighlighter(parent), session(nullptr), busy(false)
{
}

void Highlighter::setSession(script_session *session)
{
    Highlighter::session = session;
}

void Highlighter::setSessionBusy(bool busy)
{
    Highlighter::busy = busy;
}

void Highlighter::setClassFormat(script_hl_class cls, const QTextCharFormat &format)
{
    if(cls >= 0 && cls < SCRIPT_HL_N) {
        formats[cls] = format;
    }
}

QVector<EditorDiagnostic> Highlighter::analyze(const QString &filename, bool check)
{
    QVector<EditorDiagnostic> diagnostics;
    const QString text = document()->toPlainText();
    const QByteArray utf8 = text.toUtf8();
    const QByteArray fn = filename.toUtf8();
    script_analysis *an = script_analyze(busy ? nullptr : session, utf8.constData(), (size_t)utf8.size(), filename.isEmpty() ? nullptr : fn.constData(), check && !busy);
    const QStringList textLines = text.split(QChar('\n'));
    lines.clear();
    lines.resize(textLines.size());
    QVector<qsizetype> lineStart; /* Bytes */
    QVector<QVector<int>> maps;
    qsizetype pos = 0;
    for(int i = 0; i < textLines.size(); i++) {
        lines[i].text = textLines[i];
        maps.append(byteToChar(textLines[i]));
        lineStart.append(pos);
        pos += maps.last().size(); /* Bytes of line and newline */
    }
    auto locate = [&](size_t p, int *line, int *col) {
        int l = (int)(std::upper_bound(lineStart.begin(), lineStart.end(), (qsizetype)p) - lineStart.begin()) - 1;
        l = qBound(0, l, (int)lines.size() - 1);
        qsizetype b = qBound((qsizetype)0, (qsizetype)p - lineStart[l], (qsizetype)maps[l].size() - 1);
        *line = l;
        *col = maps[l][b];
    };
    for(size_t i = 0; an && i < an->n_spans; i++) {
        const script_hl_span &s = an->spans[i];
        int l1, c1, l2, c2;
        locate(s.pos, &l1, &c1);
        locate(s.pos + s.len, &l2, &c2);
        for(int l = l1; l <= l2; l++) { /* Spans can continue on the next line */
            int start = (l == l1) ? c1 : 0;
            int end = (l == l2) ? c2 : lines[l].text.size();
            if(end > start) {
                lines[l].spans.append({start, end - start, s.cls});
            }
        }
    }
    for(const script_diag *d = an ? an->diags : nullptr; d; d = d->next) {
        if(QString::fromUtf8(d->filename ? d->filename : "") != filename) { /* Loaded scripts */
            continue;
        }
        int l1, c1, l2, c2;
        locate(d->loc.pos, &l1, &c1);
        locate(d->loc.pos + d->loc.len, &l2, &c2);
        EditorDiagnostic diag;
        diag.line = l1;
        diag.start = c1;
        diag.length = (l2 == l1) ? c2 - c1 : lines[l1].text.size() - c1;
        diag.severity = d->severity == SCRIPT_DIAG_ERROR ? EditorDiagnostic::Error : (d->severity == SCRIPT_DIAG_WARNING ? EditorDiagnostic::Warning : EditorDiagnostic::Note);
        diag.message = QString::fromUtf8(d->msg);
        diagnostics.append(diag);
    }
    script_analysis_free(an);
    rehighlight();
    return diagnostics;
}

QVector<Highlighter::Span> Highlighter::analyzeLine(const QString &text) const
{
    QVector<Span> spans;
    const QByteArray utf8 = text.toUtf8();
    script_analysis *an = script_analyze(busy ? nullptr : session, utf8.constData(), (size_t)utf8.size(), nullptr, 0);
    if(!an) {
        return spans;
    }
    const QVector<int> map = byteToChar(text);
    for(size_t i = 0; i < an->n_spans; i++) {
        const script_hl_span &s = an->spans[i];
        int start = map[qMin((qsizetype)s.pos, map.size() - 1)];
        int end = map[qMin((qsizetype)(s.pos + s.len), map.size() - 1)];
        if(end > start) {
            spans.append({start, end - start, s.cls});
        }
    }
    script_analysis_free(an);
    return spans;
}

void Highlighter::highlightBlock(const QString &text)
{
    if(text.isEmpty()) {
        return;
    }
    const int n = currentBlock().blockNumber();
    QVector<Span> local;
    const QVector<Span> *spans;
    if(n >= 0 && n < lines.size() && lines[n].text == text) {
        spans = &lines[n].spans;
    } else { /* Edited since analysis */
        local = analyzeLine(text);
        spans = &local;
    }
    for(const Span &s : *spans) {
        setFormat(s.start, s.length, formats[s.cls]);
    }
}
