
#include "matrix.h"

#include <stdbool.h>

#define ABS(n) ((n) > 0 ? (n) : -(n))

struct matrix
splitrows(struct matrix A, int rstart, int rstep, int rend) {
	// rstart and rend should be both inclusive. rstep should never be 0

	struct matrix P = A;

	int l = A.zpup + A.nrows + A.zpdown;
	if ( !(0 <= rstart && rstart < l && 0 <= rend && rend < l) ) {
		// error
		// both rstart and rend must be within the matrix, not outside it
	}

	int imin, imax;
	int nsteps;
	if (rstep < 0) {
		imax = rstart;
		if (rend > rstart) {
			// error
			// would result in zero rows in output matrix
		}
		nsteps = (rstart - rend) / (-rstep) + 1;
		imin = imax + (nsteps-1)*rstep;
	} else if (rstep > 0) {
		imin = rstart;
		if (rend < rstart) {
			// error
			// would result in zero rows in output matrix
		}
		nsteps = (rend - rstart) / rstep + 1;
		imax = imin + (nsteps-1)*rstep;
	} else {
		// rstep == 0 -> error
	}

	if (imin < A.zpup) {
		P.zpup = (A.zpup-imin-1) / ABS(rstep) + 1;
	} else {
		P.zpup = 0;
	}

	if (imax >= A.zpup + A.nrows) {
		P.zpdown = (imax-A.zpup-A.nrows) / ABS(rstep) + 1;
	} else {
		P.zpdown = 0;
	}

	imin = imin + P.zpup * ABS(rstep);
	imax = imax - P.zpdown * ABS(rstep);
	if (imin > imax) {
		// error - will result in zero rows of core matrix
		P.nrows = 0;
	} else {
		P.nrows = (imax - imin) / ABS(rstep) + 1;
	}

	int startingrow = rstep > 0 ? imin : imax;
	P.istart = A.istart + A.rrun * (startingrow - A.zpup);
	P.rrun = A.rrun * rstep;

	if (rstep < 0) {
		int temp = P.zpdown;
		P.zpdown = P.zpup;
		P.zpup = temp;
	}

	return P;
}

struct matrix
splitcols(struct matrix A, int cstart, int cstep, int cend) {
	// cstart and cend should be both inclusive. cstep should never be 0

	struct matrix P = A;

	int l = A.zpleft + A.ncols + A.zpright;
	if ( !(0 <= cstart && cstart < l && 0 <= cend && cend < l) ) {
		// error
	}

	int imin, imax;
	int nsteps;
	if (cstep < 0) {
		imax = cstart;
		if (cend > cstart) {
			// error
		}
		nsteps = (cstart - cend) / (-cstep) + 1;
		imin = imax + (nsteps-1)*cstep;
	} else if (cstep > 0) {
		imin = cstart;
		if (cend < cstart) {
			// error
		}
		nsteps = (cend - cstart) / cstep + 1;
		imax = imin + (nsteps-1)*cstep;
	} else {
		// error
	}

	if (imin < A.zpleft) {
		P.zpleft = (A.zpleft-imin-1) / ABS(cstep) + 1;
	} else {
		P.zpleft = 0;
	}

	if (imax >= A.zpleft + A.ncols) {
		P.zpright = (imax-A.zpleft-A.ncols) / ABS(cstep) + 1;
	} else {
		P.zpright = 0;
	}

	imin = imin + P.zpleft * ABS(cstep);
	imax = imax - P.zpright * ABS(cstep);
	if (imin > imax) {
		// error - will result in zero cols of primary matrix
		P.ncols = 0;
	} else {
		P.ncols = (imax - imin) / ABS(cstep) + 1;
	}

	int startingcol = cstep > 0 ? imin : imax;
	P.istart = A.istart + A.crun * (startingcol - A.zpleft);
	P.crun = A.crun * cstep;

	if (cstep < 0) {
		int temp = P.zpright;
		P.zpright = P.zpleft;
		P.zpleft = temp;
	}

	return P;
}

struct matrix
zeropad(struct matrix A, int zpup, int zpdown, int zpleft, int zpright) {
	// sanity checks: only allow non negative inputs

	struct matrix P = A;
	P.zpup += zpup;
	P.zpdown += zpdown;
	P.zpright += zpright;
	P.zpleft += zpleft;

	return P;
}

mtype
mget(struct matrix A, int row, int col) {
	// make sanity checks on row and col. Must be in range for successful output
	if (row < A.zpup) return 0;
	if (col < A.zpleft) return 0;
	if (row >= A.zpup+A.nrows) return 0;
	if (col >= A.zpleft+A.ncols) return 0;
	int i = A.istart + A.rrun*(row-A.zpup) + A.crun*(col-A.zpleft);
	return A.arr[i];
}

mtype
mset(struct matrix A, int row, int col, mtype x) {
	// make sanity checks on row and col. Must be in range for successful output
	// cannot set values on zero padded elements (fails silently)
	if (row < A.zpup) return 0;
	if (col < A.zpleft) return 0;
	if (row >= A.zpup+A.nrows) return 0;
	if (col >= A.zpleft+A.ncols) return 0;
	int i = A.istart + A.rrun*(row-A.zpup) + A.crun*(col-A.zpleft);
	return A.arr[i] = x;
}

int
getnrows(struct matrix A) {
	return A.zpup + A.nrows + A.zpdown;
}

int 
getncols(struct matrix A) {
	return A.zpleft + A.ncols + A.zpright;
}

struct matrix
newmatrix(mtype *arr, int size, int nrows, int ncols) {
	// make some sanity checks here (nrows, ncols > 0); size > nrows * ncols
	// array must be non null
	struct matrix A = {
		.arr = arr,
		.size = size,
		.istart = 0,
		.ncols = ncols,
		.nrows = nrows,
		.rrun = ncols,
		.crun = 1,
		.zpup = 0,
		.zpdown = 0,
		.zpleft = 0,
		.zpright = 0,
	};	
	return A;
}
