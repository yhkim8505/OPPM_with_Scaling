#pragma once
#include <algorithm>
#include <vector>
#include <ctime>
using namespace std;

clock_t elapsed, elapsedTotalScaling;
double prepTimeTxt = 0, prepTimePat = 0, prepTimeScaledPat = 0, compTime = 0, step1_1 = 0, step1_2 = 0, step2 = 0;
double prepTimeTxtSOPPM = 0;
int constantRun = 0;
int constantRun2times = 0;

#define START_WATCH(sec) \
{\
 elapsed = -clock(); \
}\

#define STOP_WATCH(sec) \
{\
 elapsed += clock();\
 sec += (float)elapsed/CLOCKS_PER_SEC;\
}\

#define START_WATCH_SCALING(sec) \
{\
 elapsedTotalScaling = -clock(); \
}\

#define STOP_WATCH_SCALING(sec) \
{\
 elapsedTotalScaling += clock();\
 sec += (float)elapsedTotalScaling/CLOCKS_PER_SEC;\
}\

#define PRINT_TIME(qstr, time, cnt) \
{\
 printf("[%5s: %.5f s, %.5d]\n",qstr,time,cnt);\
}\

#define MIN(a,b) ((a)<(b))?(a):(b)
#define MAX(a,b) ((a)>(b))?(a):(b)
#define IS_INTEGER(x) ((ceil(x))==(floor(x)))?(true):(false)

#define NUM_RUN 20			// max num of run
#define NUM_K 100			// max scale
int distri_runcase_k[NUM_RUN][NUM_K];
int caseNum[NUM_RUN];

void all_nearest_small_values(int* ip, int* op, int n)
{
	int* s = new int[n];
	int top = 0;

	for (int i = 0; i < n; i++) {
		while (top > 0 && s[top - 1] > ip[i]) top--;
		op[i] = (top == 0) ? -1 : s[top - 1];
		s[top++] = ip[i];
	}
	delete[] s;
}

void location_tables(int* p, int* lmax, int* lmin, int n)
{
	typedef struct _elem {
		int val, idx;

		static bool less_elem(const _elem& p1, const _elem& p2) {
			if (p1.val == p2.val) return p1.idx < p2.idx;
			return p1.val < p2.val;
		}

		static bool greater_elem(const _elem& p1, const _elem& p2) {
			if (p1.val == p2.val) return p1.idx < p2.idx;
			return p1.val > p2.val;
		}
	} elem;

	int* ip = new int[n];
	int* op = new int[n];
	elem* e = new elem[n];
	for (int i = 0; i < n; i++) { e[i].val = p[i]; e[i].idx = i; }

	// LMax
	std::sort(e, e + n, e[0].less_elem);
	for (int i = 0; i < n; i++) ip[i] = e[i].idx;
	all_nearest_small_values(ip, op, n);
	for (int i = 0; i < n; i++) lmax[ip[i]] = op[i];

	// LMin
	std::sort(e, e + n, e[0].greater_elem);
	for (int i = 0; i < n; i++) ip[i] = e[i].idx;
	all_nearest_small_values(ip, op, n);
	for (int i = 0; i < n; i++) lmin[ip[i]] = op[i];

	delete[] ip;
	delete[] op;
	delete[] e;
}

void location_tables(std::vector<int>& p, int* lmax, int* lmin, int n)
{
	typedef struct _elem {
		int val, idx;

		static bool less_elem(const _elem& p1, const _elem& p2) {
			if (p1.val == p2.val) return p1.idx < p2.idx;
			return p1.val < p2.val;
		}

		static bool greater_elem(const _elem& p1, const _elem& p2) {
			if (p1.val == p2.val) return p1.idx < p2.idx;
			return p1.val > p2.val;
		}
	} elem;

	int* ip = new int[n];
	int* op = new int[n];
	elem* e = new elem[n];
	for (int i = 0; i < n; i++) { e[i].val = p[i]; e[i].idx = i; }

	// LMax
	std::sort(e, e + n, e[0].less_elem);
	for (int i = 0; i < n; i++) ip[i] = e[i].idx;
	all_nearest_small_values(ip, op, n);
	for (int i = 0; i < n; i++) lmax[ip[i]] = op[i];

	// LMin
	std::sort(e, e + n, e[0].greater_elem);
	for (int i = 0; i < n; i++) ip[i] = e[i].idx;
	all_nearest_small_values(ip, op, n);
	for (int i = 0; i < n; i++) lmin[ip[i]] = op[i];

	delete[] ip;
	delete[] op;
	delete[] e;
}

void failure_func(int* p, int* phi, int* lmax, int* lmin, int n)
{
	phi[0] = 0;
	int q = 0;
	for (int i = 1; i < n; i++) {
		int j1 = lmax[q];
		int j2 = lmin[q];
		while (q > 0 && \
			(j1 == -1 || p[i - q + j1] < p[i]) ^ (j2 == -1 || p[i] < p[i - q + j2])) {
			q = phi[q - 1];
			j1 = lmax[q];
			j2 = lmin[q];
		}
		q++;
		phi[i] = q;
	}
}

void failure_func(std::vector<double>& p, int* phi, int m)
{
	phi[0] = 0;
	int q = 0;
	for (int i = 1; i < m; i++) {
		while (q > 0 && p[q] != p[i])
			q = phi[q - 1];
		if (p[q] == p[i]) q++;
		phi[i] = q;
	}
}

// construct except for the both end character.
void opfailure_func(int* p, int* phi, int* lmax, int* lmin, int n)
{
	phi[0] = 0;
	int q = 0;
	for (int i = 1; i < n; i++) {
		int j1 = lmax[q];
		int j2 = lmin[q];
		while (q > 0 && (j1 == -1 || p[i - q + j1] < p[i]) ^ (j2 == -1 || p[i] < p[i - q + j2])) {		// mismatch
			q = phi[q - 1];
			j1 = lmax[q];
			j2 = lmin[q];
		}
		q++;
		phi[i] = q;
	}
}

int kmp_search(int* P, int* T, int* phi, int* lmax, int* lmin, int m, int n)
{
	int occ = 0;
	int q = 0;
	for (int i = 0; i < n; i++) {
		int j1 = lmax[q];
		int j2 = lmin[q];
		while (q > 0 && ((j1 == -1 || T[i - q + j1] < T[i]) ^ (j2 == -1 || T[i] < T[i - q + j2]))) {
			q = phi[q - 1];
			j1 = lmax[q];
			j2 = lmin[q];
		}
		q++;
		if (q == m) {
			occ++;
			q = phi[q - 1];
			//printf("%d ", i);
		}
	}

	return occ;
}

int kmp_search(int* P, std::vector<int>& T, int* phi, int* lmax, int* lmin, int m, int n)
{
	int occ = 0;
	int q = 0;
	for (int i = 0; i < n; i++) {
		int j1 = lmax[q];
		int j2 = lmin[q];
		while (q > 0 && ((j1 == -1 || T[i - q + j1] < T[i]) ^ (j2 == -1 || T[i] < T[i - q + j2]))) {
			q = phi[q - 1];
			j1 = lmax[q];
			j2 = lmin[q];
		}
		q++;
		if (q == m) {
			occ++;
			q = phi[q - 1];
			//printf("%d ", i);
		}
	}

	return occ;
}

static inline bool test_scaled_iso(int* p, int* lmax, int* lmin, int n, int a, int b)
{
	int j1 = 0, j2 = 0;
	int prev = 0, succ = 0;
	for (int i = 1; i < n - 1; i++) {
		j1 = lmax[i];
		j2 = lmin[i];
		(j1 == 0 || j1 == -1) ? prev = a : prev = p[j1];
		(j2 == 0 || j2 == -1) ? succ = a : succ = p[j2];
		if ((j1 == -1 || prev < p[i]) ^ (j2 == -1 || p[i] < succ)) return false;
	}
	// check the last character
	j1 = lmax[n - 1];
	j2 = lmin[n - 1];
	(j1 == 0 || j1 == -1) ? prev = a : prev = p[j1];
	(j2 == 0 || j2 == -1) ? succ = a : succ = p[j2];
	if ((j1 == -1 || prev < b) ^ (j2 == -1 || b < succ)) return false;
	return true;
}

// the quotient string based algorithm
// Case 1: pat_run.size() == 1
// O(n^2/m)-time algorithm
int search1(std::vector<int>& T_ch, std::vector<int>& T_run, std::vector<int>& P_ch, std::vector<int>& P_run, int n, int m)
{
	int occ = 0;
	int i = 0;
	char patternSlope = (P_ch[0] < P_ch[1]) ? 1 : (P_ch[0] == P_ch[1]) ? 0 : -1;
	char textSlope = 0;
	for (int j = 0; j < n; j++) {
		textSlope = (T_ch[j] < T_ch[j + 1]) ? 1 : (T_ch[j] == T_ch[j + 1]) ? 0 : -1;
		if (textSlope == patternSlope) { // check order-isomorphism for cusps
			// scaled pattern of different length can appeare at the same position.
			for (int offset = 0; offset <= T_run[j] - P_run[0]; ++offset) {
				for (int k = 1; k <= (T_run[j] - offset) / P_run[0]; ++k) {	// only check integer
					occ++;
					distri_runcase_k[m][k]++;
					//printf("%d, %d\n", i + offset, k);
					if (i + offset >= 946018 && i + offset <= 946418) {
						constantRun++;
						if(k >= 2)
							constantRun2times++;
					}
				}
			}
		}
		i += T_run[j];
	}
	return occ;
}

// the quotient string based algorithm
// when pat_run.size() == 2
// O(n)-time algorithm
int search2(int* T, std::vector<int>& T_ch, std::vector<int>& T_run, std::vector<int>& P_run, int* lmax, int* lmin, int n, int m)
{
	int occ = 0;
	int k = 0;
	int a = 0;		// the first character of the substring of T
	int b = 0;		// the last character of the substring of T
	int i = 0;
	for (int j = 0; j < n - 1; j++) {
		i += T_run[j];
		k = MIN(T_run[j] / P_run[0], T_run[j + 1] / P_run[1]);	// compute scale

		// scaled pattern of different length can appeare at the same cusps.
		while (k >= 1) {
			a = T[i - k * P_run[0]];	// the first character for checking order-isomorphism
			b = T[i + k * P_run[1]];	// the last character for checking order-isomorphism
			if (test_scaled_iso(&T_ch[j], lmax, lmin, m + 1, a, b)) {
				occ++;
				distri_runcase_k[m][k]++;
				//printf("%d, %d\n", i - k * P_run[0], k);
				if (i - k * P_run[0] >= 946018 && i - k * P_run[0] <= 946418) {
					constantRun++;
					if (k >= 2)
						constantRun2times++;
				}
			}
			k--;
		}
	}

	return occ;
}

// the quotient string based algorithm
// when pat_run.size() == 3
// O(n)-time algorithm
int search3(int* T, std::vector<int>& T_ch, std::vector<int>& T_run, std::vector<int>& P_run, int* lmax, int* lmin, int n, int m)
{
	int occ = 0;
	int k = 0;
	int a = 0;		// the first character of the substring of T
	int b = 0;		// the last character of the substring of T
	int i = 0;
	int tailRun = P_run[1] + P_run[2];
	double temp = 0.0;

	for (int j = 0; j < n - 2; j++) {
		i += T_run[j];
		temp = (double)T_run[j + 1] / P_run[1];	// compute and check the integer scale
		if (IS_INTEGER(temp) && ((int)temp >= 1)) {	// the second run must be the integer scale
			k = (int)temp;
			if ((T_run[j] >= k * P_run[0]) && (T_run[j + 2] >= k * P_run[2])) {
				a = T[i - k * P_run[0]];	// the first character for checking order-isomorphism
				b = T[i + k * tailRun];		// the last character for checking order-isomorphism
				if (test_scaled_iso(&T_ch[j], lmax, lmin, m + 1, a, b)) {
					occ++;
					distri_runcase_k[m][k]++;
					//printf("%d, %d\n", i - k * P_run[0], k);
					if (i - k * P_run[0] >= 946018 && i - k * P_run[0] <= 946418) {
						constantRun++;
						if (k >= 2)
							constantRun2times++;
					}
				}
			}
		}
	}

	return occ;
}

// the quotient string based algorithm
int search4_kmp(int* T, std::vector<int>& T_ch, std::vector<int>& T_run, std::vector<double>& T_quot, std::vector<int>& P_ch, std::vector<int>& P_run,
	std::vector<double>& P_quot, int* phi, int* phi_ch, int pLen, int* lmax, int* lmin, int n, int m)
{
	int occ = 0;
	int q = 0;
	int k = 0;
	int a = 0, b = 0;		// the first and last character of the substring of T
	int i = 0;
	int startIndex = 0;
	double temp = 0.0;
	std::vector<int> match_j;
	std::vector<int> match2_j;


	// Step 1
	// Step 1-1: Runs an exact pattern matching for two quotient strings T^Q and P^Q.
	// I used the KMP algorithm.
	// It seem to be not easy using BM algorithm because it's difficult to fix the alphabet size of a quotient string.
	START_WATCH(step1_1);
	for (int j = 0; j < n - 3; ++j) {
		while (q > 0 && P_quot[q] != T_quot[j])
			q = phi[q - 1];
		if (P_quot[q] == T_quot[j]) {
			q++;
		}
		if (q == P_quot.size()) {	// check both end points and order-isomorphism
			match_j.push_back(j - q + 2);
			q = phi[q - 1];
		}
	}
	STOP_WATCH(step1_1);

	// Step 1-2: Runs an OPPM algorithm for T^¥Ò and P^¥Ò of center string of P.
	// I used the OPPM algorithm based on KMP.
	START_WATCH(step1_2);
	q = 0;
	for (int j = 0; j < n; ++j) {
		int j1 = lmax[q];
		int j2 = lmin[q];
		while (q > 0 && ((j1 == -1 || T_ch[j - q + j1] < T_ch[j]) ^ (j2 == -1 || T_ch[j] < T_ch[j - q + j2]))) {
			q = phi_ch[q - 1];
			j1 = lmax[q];
			j2 = lmin[q];
		}
		q++;
		if (q == m - 1) {
			match2_j.push_back(j - q + 1);
			q = phi_ch[q - 1];
		}
	}
	STOP_WATCH(step1_2);

	// Step 2
	START_WATCH(step2);
	unsigned int i1 = 0;
	unsigned int i2 = 0;
	int current = 0;
	int prev = 0, succ = 0;
	while (i1 < match_j.size() && i2 < match2_j.size()) {
		if (match_j[i1] == match2_j[i2]) {
			int j = match_j[i1];
			for (; current < j; ++current) {
				i += T_run[current];
			}
			i1++;
			i2++;
			temp = (double)T_run[j] / P_run[1];		// compute the integer scale

			if (IS_INTEGER(temp) && ((int)temp >= 1)) {
				k = (int)temp;
				startIndex = i - k * P_run[0];

				if (startIndex >= 0 && (T_run[j - 1] >= k * P_run[0]) && (T_run[j + m - 2] >= k * P_run[m - 1])) {
					a = T[startIndex];	// the first character for checking order-isomorphism
					b = T[startIndex + k * (pLen - 1)];
					// Check the last character
					int j1 = lmax[P_ch.size() - 2];
					int j2 = lmin[P_ch.size() - 2];
					if ((j1 == -1 || T_ch[j + j1] < b) ^ (j2 == -1 || b < T_ch[j + j2])) {
						continue;
					}
					// Check the first character
					j1 = lmax[P_ch.size() - 1];
					j2 = lmin[P_ch.size() - 1];
					(j1 == (P_ch.size() - 2) || j1 == -1) ? prev = b : prev = T_ch[j + j1];
					(j2 == (P_ch.size() - 2) || j2 == -1) ? succ = b : succ = T_ch[j + j2];
					if ((j1 == -1 || prev < a) ^ (j2 == -1 || a < succ)) {
						continue;
					}
					occ++;
					distri_runcase_k[m][k]++;
					//printf("%d, %d\n", startIndex, k);
					if (startIndex >= 946018 && startIndex <= 946418) {
						constantRun++;
						if (k >= 2)
							constantRun2times++;
					}
				}
			}
		}
		else if (match_j[i1] < match2_j[i2])
			i1++;
		else
			i2++;
	}
	match_j.clear();
	match2_j.clear();
	STOP_WATCH(step2);
	return occ;
}