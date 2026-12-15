# SPDX-License-Identifier: Apache-2.0
from crystal_order import fit,test
from project_order import run
if __name__=='__main__':
    fit('relaxed',644715)
    test('relaxed',644815)
    run('relaxed',644815,36,8)
