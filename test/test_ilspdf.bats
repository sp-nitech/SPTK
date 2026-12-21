#!/usr/bin/env bats
# ------------------------------------------------------------------------ #
# Copyright 2021 SPTK Working Group                                        #
#                                                                          #
# Licensed under the Apache License, Version 2.0 (the "License");          #
# you may not use this file except in compliance with the License.         #
# You may obtain a copy of the License at                                  #
#                                                                          #
#     http://www.apache.org/licenses/LICENSE-2.0                           #
#                                                                          #
# Unless required by applicable law or agreed to in writing, software      #
# distributed under the License is distributed on an "AS IS" BASIS,        #
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. #
# See the License for the specific language governing permissions and      #
# limitations under the License.                                           #
# ------------------------------------------------------------------------ #

sptk3=tools/sptk/bin
sptk4=bin
tmp=test_ilspdf
data=asset/data.short

setup() {
    mkdir -p $tmp
}

teardown() {
    rm -rf $tmp
}

@test "ilspdf: reversibility" {
    $sptk3/x2x +sd $data | $sptk3/frame -l 400 -p 80 |
        $sptk3/window -l 400 -w 1 -n 1 |
        $sptk3/lpc -l 400 -m 12 > $tmp/0
    $sptk4/lpc2lsp -m 12 $tmp/0 > $tmp/1
    $sptk4/lpc2lsp -m 12 -k 1 $tmp/0 > $tmp/2
    $sptk3/nrand -l 19200 > $tmp/3
    lsp=("$tmp/1" "$tmp/2" "$tmp/1")
    for k in $(seq 0 2); do
        for w in $(seq 0 1); do
            $sptk4/lspdf -m 12 -p 80 -k "$k" -w "$w" "${lsp[$k]}" $tmp/3 |
                $sptk4/ilspdf -m 12 -p 80 -k "$k" -w "$w" "${lsp[$k]}" > $tmp/4
            run $sptk4/aeq $tmp/3 $tmp/4
            [ "$status" -eq 0 ]
        done
    done
}

@test "ilspdf: high order" {
    $sptk3/x2x +sd $data | $sptk3/frame -l 400 -p 80 |
        $sptk3/window -l 400 -w 1 -n 1 |
        $sptk3/lpc -l 400 -m 80 |
        $sptk4/lpc2lsp -m 80 |
        $sptk3/bcut +d -s 8100 -e 8180 > $tmp/1
    $sptk4/lsp2lpc -m 80 $tmp/1 > $tmp/2
    $sptk3/nrand -l 19200 > $tmp/3
    $sptk4/poledf -m 80 -p 19200 -i 0 $tmp/2 $tmp/3 |
        $sptk4/ilspdf -m 80 -p 19200 -i 0 -w 1 $tmp/1 > $tmp/4
    run $sptk4/aeq $tmp/3 $tmp/4
    [ "$status" -eq 0 ]
}

@test "ilspdf: identity" {
    $sptk3/step -l 10 > $tmp/1
    $sptk3/nrand -l 10 > $tmp/2
    $sptk4/ilspdf -m 0 -i 0 -p 1 $tmp/1 $tmp/2 > $tmp/3
    run $sptk4/aeq $tmp/2 $tmp/3
    [ "$status" -eq 0 ]
}

@test "ilspdf: valgrind" {
    $sptk3/nrand -l 10 > $tmp/1
    $sptk3/nrand -l 10 > $tmp/2
    run valgrind $sptk4/ilspdf -m 1 -i 0 -p 1 $tmp/1 $tmp/2
    [ "$(echo "${lines[-1]}" | sed -r 's/.*SUMMARY: ([0-9]*) .*/\1/')" -eq 0 ]
}
