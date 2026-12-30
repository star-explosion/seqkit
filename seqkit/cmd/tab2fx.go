// Copyright © 2016-2026 Wei Shen <shenwei356@gmail.com>
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
// THE SOFTWARE.

package cmd

import (
	"bufio"
	"bytes"
	"fmt"
	"runtime"

	"github.com/shenwei356/util/byteutil"
	"github.com/shenwei356/xopen"
	"github.com/spf13/cobra"
)

// tab2faCmd represents the tab2fx command
var tab2faCmd = &cobra.Command{
	GroupID: "format",

	Use:   "tab2fx",
	Short: "convert tabular format to FASTA/Q format",
	Long: `convert tabular format (first two/three columns) to FASTA/Q format

Columns after the third are ignored. For FASTQ output, sequence and quality
lengths must match. Empty input files are skipped.

`,
	Run: func(cmd *cobra.Command, args []string) {
		config := getConfigs(cmd)
		lineWidth := config.LineWidth
		fastqWidth := 0 // FASTQ stays unwrapped unless the user specifies a width.
		if config.LineWidthChanged {
			fastqWidth = lineWidth
		}
		outFile := config.OutFile
		runtime.GOMAXPROCS(config.Threads)

		files := getFileListFromArgsAndFile(cmd, args, !config.SkipFileCheck, "infile-list", !config.SkipFileCheck)
		checkOutputFiles(files, []string{outFile}, !config.SkipFileCheck)

		commentPrefixes := getFlagStringSlice(cmd, "comment-line-prefix")
		bufferSizeS := getFlagString(cmd, "buffer-size")
		if bufferSizeS == "" {
			checkError(fmt.Errorf("value of buffer size. supported unit: K, M, G"))
		}
		bufferSize, err := ParseByteSize(bufferSizeS)
		if err != nil || bufferSize <= 0 || bufferSize > int64(^uint(0)>>1) {
			checkError(fmt.Errorf("invalid buffer size: require a positive size within the platform integer range; units: K, M, G"))
		}

		outfh, err := config.openOutput(outFile)
		checkError(err)
		defer closeOutput(outfh)

		// Write can bypass an empty buffer for large slices. Keep WriteString's
		// buffering for large headers and unwrapped FASTQ fields so a later
		// parse error leaves the same output prefix.
		writeText := func(p []byte) {
			if len(p) > outfh.Size() {
				outfh.WriteString(string(p))
			} else {
				outfh.Write(p)
			}
		}

		writeHeader := func(prefix byte, name []byte) {
			if len(name)+2 > outfh.Size() {
				outfh.WriteString(string(prefix) + string(name) + "\n")
				return
			}
			outfh.WriteByte(prefix)
			outfh.Write(name)
			outfh.WriteByte('\n')
		}

		var isCommentLine, isFastq bool
		var scanner *bufio.Scanner
		var fh *xopen.Reader
		buf := make([]byte, min(bufferSize, 64<<10)) // Preserve the limit without eagerly reserving 1 GiB.
		for _, file := range files {
			fh, err = xopen.Ropen(file)
			if err == xopen.ErrNoContent {
				continue
			}
			checkError(err)

			scanner = bufio.NewScanner(fh)
			scanner.Buffer(buf, int(bufferSize))

			isFastq = false
			for scanner.Scan() {
				line := bytes.TrimRight(scanner.Bytes(), "\r\n")

				if len(line) == 0 {
					continue
				}
				// check comment line
				isCommentLine = false
				for _, p := range commentPrefixes {
					if bytes.HasPrefix(line, []byte(p)) {
						isCommentLine = true
						break
					}
				}
				if isCommentLine {
					continue
				}

				// Consume the fields before the next Scan reuses the line buffer.
				name, fields, ok := bytes.Cut(line, _tab)
				if !ok {
					checkError(fmt.Errorf("at least two columns needed: %s", line))
				}
				seq, rest, hasQual := bytes.Cut(fields, _tab)
				qual, _, _ := bytes.Cut(rest, _tab)

				// Use one scratch buffer per record for large direct writes.
				var rowBuf *bytes.Buffer
				writeWrapped := func(field []byte, width int) {
					if width > 0 && len(field) > width {
						// A single Write fills a partial buffer first, then sends
						// any remainder larger than the buffer directly. Preserve
						// that write in case a later record fails to parse.
						limit := outfh.Size()
						if outfh.Buffered() > 0 {
							limit += outfh.Available()
						}
						breaks := (len(field) - 1) / width
						if len(field) > limit-breaks {
							field, rowBuf = byteutil.WrapByteSlice2(field, width, rowBuf)
						} else {
							for len(field) > width {
								outfh.Write(field[:width])
								outfh.WriteByte('\n')
								field = field[width:]
							}
						}
					}
					outfh.Write(field)
				}

				if hasQual && (len(qual) > 0 || isFastq) {
					if len(seq) != len(qual) {
						checkError(fmt.Errorf("sequence and quality lengths differ in %s", file))
					}
					isFastq = true
					writeHeader('@', name)
					if fastqWidth > 0 {
						writeWrapped(seq, fastqWidth)
						outfh.WriteString("\n+\n")
						writeWrapped(qual, fastqWidth)
					} else {
						writeText(seq)
						outfh.WriteString("\n+\n")
						writeText(qual)
					}
				} else {
					writeHeader('>', name)
					writeWrapped(seq, lineWidth)
				}
				outfh.WriteByte('\n')
			}
			checkError(scanner.Err())
			checkError(fh.Close())
		}
	},
}

func init() {
	RootCmd.AddCommand(tab2faCmd)
	tab2faCmd.Flags().StringSliceP("comment-line-prefix", "p", []string{"#", "//"}, "comment line prefix")
	tab2faCmd.Flags().StringP("buffer-size", "b", "1G", `size of buffer, supported unit: K, M, G (base 1024). You need increase the value when "bufio.Scanner: token too long" error reported`)
}
