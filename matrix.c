
#include "matrix.h"

#include <error.h>
#include <stdlib.h>

struct matrix
splitrows(struct matrix A, int rstart, int rstep, int rend) {
	// rstart and rend should be both inclusive. rstep should never be 0

	struct matrix P = A;

	int l = A.zpup + A.nrows + A.zpdown;
	if ( !(0 <= rstart && rstart < l && 0 <= rend && rend < l) ) {
		error_at_line(0, 0, __FILE__, __LINE__, "Both rstart and rend must be within matrix bounds");
		abort();
	}

	int imin, imax;
	int nsteps;
	if (rstep < 0) {
		imax = rstart;
		if (rend > rstart) {
			error_at_line(0, 0, __FILE__, __LINE__, "The output matrix will have zero rows");
			abort();
		}
		nsteps = (rstart - rend) / (-rstep) + 1;
		imin = imax + (nsteps-1)*rstep;
	} else if (rstep > 0) {
		imin = rstart;
		if (rend < rstart) {
			error_at_line(0, 0, __FILE__, __LINE__, "The output matrix will have zero rows");
			abort();
		}
		nsteps = (rend - rstart) / rstep + 1;
		imax = imin + (nsteps-1)*rstep;
	} else {
		error_at_line(0, 0, __FILE__, __LINE__, "rstep should never be 0");
		abort();
	}

	if (imin < A.zpup) {
		P.zpup = (A.zpup-imin-1) / abs(rstep) + 1;
	} else {
		P.zpup = 0;
	}

	if (imax >= A.zpup + A.nrows) {
		P.zpdown = (imax-A.zpup-A.nrows) / abs(rstep) + 1;
	} else {
		P.zpdown = 0;
	}

	imin = imin + P.zpup * abs(rstep);
	imax = imax - P.zpdown * abs(rstep);
	if (imin > imax) {
		error_at_line(0, 0, __FILE__, __LINE__, "Number of rows in CORE matrix will be zero");
		abort();
	} else {
		P.nrows = (imax - imin) / abs(rstep) + 1;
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
		error_at_line(0, 0, __FILE__, __LINE__, "Both cstart and cend must be within matrix bounds");
		abort();
	}

	int imin, imax;
	int nsteps;
	if (cstep < 0) {
		imax = cstart;
		if (cend > cstart) {
			error_at_line(0, 0, __FILE__, __LINE__, "The output matrix will have zero cols");
			abort();
		}
		nsteps = (cstart - cend) / (-cstep) + 1;
		imin = imax + (nsteps-1)*cstep;
	} else if (cstep > 0) {
		imin = cstart;
		if (cend < cstart) {
			error_at_line(0, 0, __FILE__, __LINE__, "The output matrix will have zero cols");
			abort();
		}
		nsteps = (cend - cstart) / cstep + 1;
		imax = imin + (nsteps-1)*cstep;
	} else {
		error_at_line(0, 0, __FILE__, __LINE__, "cstep should never be 0");
		abort();
	}

	if (imin < A.zpleft) {
		P.zpleft = (A.zpleft-imin-1) / abs(cstep) + 1;
	} else {
		P.zpleft = 0;
	}

	if (imax >= A.zpleft + A.ncols) {
		P.zpright = (imax-A.zpleft-A.ncols) / abs(cstep) + 1;
	} else {
		P.zpright = 0;
	}

	imin = imin + P.zpleft * abs(cstep);
	imax = imax - P.zpright * abs(cstep);
	if (imin > imax) {
		error_at_line(0, 0, __FILE__, __LINE__, "Number of cols in CORE matrix will be zero");
		abort();
	} else {
		P.ncols = (imax - imin) / abs(cstep) + 1;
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
	if (zpup < 0 || zpdown < 0 || zpleft < 0 || zpright < 0) {
		error_at_line(0, 0, __FILE__, __LINE__, "Only non negative values of zpup, zpdown, zpleft, zpright are allowed");
		abort();
	}
	struct matrix P = A;
	P.zpup += zpup;
	P.zpdown += zpdown;
	P.zpright += zpright;
	P.zpleft += zpleft;
	return P;
}

int
getnrows(struct matrix A) {
	return A.zpup + A.nrows + A.zpdown;
}

int 
getncols(struct matrix A) {
	return A.zpleft + A.ncols + A.zpright;
}

mtype
mget(struct matrix A, int row, int col) {
	if (row < 0 || row >= getnrows(A) || col < 0 || col >= getncols(A)) {
		error_at_line(0, 0, __FILE__, __LINE__, "Value of row or col is out of range");
		abort();
	}
	if (row < A.zpup) return 0;
	if (col < A.zpleft) return 0;
	if (row >= A.zpup+A.nrows) return 0;
	if (col >= A.zpleft+A.ncols) return 0;
	int i = A.istart + A.rrun*(row-A.zpup) + A.crun*(col-A.zpleft);
	return A.arr[i];
}

void
mset(struct matrix A, int row, int col, mtype x) {
	if (row < 0 || row >= getnrows(A) || col < 0 || col >= getncols(A)) {
		error_at_line(0, 0, __FILE__, __LINE__, "Value of row or col is out of range");
		abort();
	}
	if (row < A.zpup || col < A.zpleft || row >= A.zpup+A.nrows || col >= A.zpleft+A.ncols) {
		if (x != 0) {
			error_at_line(0, 0, __FILE__, __LINE__, "Cannot set non zero value in zero padded region");
			abort();
		}
	} else {
		int i = A.istart + A.rrun*(row-A.zpup) + A.crun*(col-A.zpleft);
		A.arr[i] = x;
	}
}

struct matrix
newmatrix(mtype *arr, int size, int nrows, int ncols) {
	if (nrows < 1 || ncols < 1) {
		error_at_line(0, 0, __FILE__, __LINE__, "ncols and nrows must be positive non zero values");
		abort();
	}
	if (size < nrows*ncols) {
		error_at_line(0, 0, __FILE__, __LINE__, "size should be at least nrows*ncols");
		abort();
	}
	if (arr == NULL) {
		error_at_line(0, 0, __FILE__, __LINE__, "Array arr must be non-NULL");
		abort();
	}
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
