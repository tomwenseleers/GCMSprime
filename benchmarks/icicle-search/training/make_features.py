from fit_priority import pairs, np, sys
t,iq,ir,hit=pairs("final",sys.argv[1])
r=t[ir]
np.column_stack([iq,r['rid'],ir//1024,r['spos'],r['npos'],r['ri'],r['half'],r['nnz']]).astype('<i4').tofile('addresses.i32')
hit.tofile('hit.bool')
