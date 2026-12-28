#define _CRT_SECURE_NO_WARNINGS
#include <iostream>
#include <cstdlib>
#include <fstream>
#include "scaledOPPM.h"

#define EXPERIMENTS 100

const static int fac[10] = { 1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880 };
const static int p_len[4] = { 5, 7, 9, 11 };
const static int q_len[3] = { 3, 4, 5 };
const static int a_size[4] = { 2, 4, 26, (1 << 30) };
//const static int n = 1'000'000;
const static int cPat = 1;
//int txt[n];

void computeRunLengthString(int* txt, vector<int>& txt_ch, vector<int>& txt_run, int len) {
	txt_ch.push_back(txt[0]);
	int run_cnt = 1;
	char previousSlope = (txt[0] < txt[1]) ? 1 : (txt[0] == txt[1]) ? 0 : -1;
	char currentSlope = 0;
	for (int k = 2; k < len; k++) {
		currentSlope = (txt[k - 1] < txt[k]) ? 1 : (txt[k - 1] == txt[k]) ? 0 : -1;		// ternary encoding
		(previousSlope ^ currentSlope) ? txt_ch.push_back(txt[k - 1]), txt_run.push_back(run_cnt), run_cnt = 1 : ++run_cnt;
		previousSlope = currentSlope;
	}
	txt_ch.push_back(txt[len - 1]);
	txt_run.push_back(run_cnt);
}

int main()
{
	// start
	freopen("test_results_for_Random_linear_monotonic.txt", "w", stdout);
	char inputFileName[100];
	int tmp = 0;

	vector<int> txt_ch;
	vector<int> txt_run;
	vector<int> pat_ch;
	vector<int> pat_run;

	int cnt = 0;
	int a_idx = 2;	// alpha = 26
	//for (int a_idx = 0; a_idx < 4; a_idx++) {
	for (int n = 100; n <= 1'000; n += 100) {
	//for (int n = 1'000; n <= 10'000; n += 1'000) {
		int* txt = new int[n];
		int alpha = a_size[a_idx];
		sprintf_s(inputFileName, "../Input_Random_textLen/monotonicIncreasing_tLen_%d.txt", n);
		ifstream fin(inputFileName, ios::in);

		prepTimeTxt = 0;
		prepTimeTxtSOPPM = 0;
		// ************************************************************************
		// Preprocessing the text of a serial OPPM algorithm based on KMP algorithm
		// ************************************************************************
		START_WATCH(prepTimeTxt);
		fin >> tmp;	// input information for n
		for (int k = 0; k < n; k++)
			fin >> txt[k];
		fin.close();
		STOP_WATCH(prepTimeTxt);

		// ************************************************************************
		// Preprocessing the text of a serial 'scaled' OPPM algorithm based on KMP algorithm
		// ************************************************************************
		START_WATCH(prepTimeTxtSOPPM);
		vector<double> txt_quot;
		computeRunLengthString(txt, txt_ch, txt_run, n);
		//// compute quotient string of text
		//txt_quot.resize(txt_run.size() - 3);		// n' - 3
		//for (unsigned k = 0; k < txt_run.size() - 3; k++) {
		//	txt_quot[k] = (double)txt_run[k + 1] / txt_run[k + 2];
		//}
		STOP_WATCH(prepTimeTxtSOPPM);

		// ************************************************************************
		// End of Preprocessing the text
		// ************************************************************************

		for (int p_idx = 1; p_idx < 2; p_idx++) {	// m = 7
			long long cBMHq = 0, cKMP = 0, cHY = 0, cHY2 = 0, cSKMP = 0;// , cSKMP1 = 0, cSKMP2 = 0, cSKMP3 = 0, cSKMP4 = 0;
			double tBMHq = 0, tKMP = 0, tHY = 0, tHY2 = 0, tSKMP = 0;
			prepTimePat = 0, prepTimeScaledPat = 0, compTime = 0, step1_1 = 0, step1_2 = 0, step2 = 0;

			//memset(caseNum, 0, sizeof(int) * NUM_RUN);
			//memset(distri_runcase_k, 0, sizeof(int) * NUM_RUN * NUM_K);
			int* pat[cPat];
			int m = p_len[p_idx];

			sprintf_s(inputFileName, "../Input_Random_textLen/monotonicIncreasing_pLen_%d_%d.txt", m, cPat);
			ifstream fin(inputFileName, ios::in);

			START_WATCH(prepTimePat);
			fin >> tmp >> tmp;	// input information for m, cPat
			for (int i = 0; i < cPat; i++) {
				pat[i] = new int[m];
				for (int k = 0; k < m; k++)
					fin >> pat[i][k];
			}
			fin.close();
			STOP_WATCH(prepTimePat);
			//prepTimePat /= EXPERIMENTS;

			int* phi = new int[m];		// Failure function
			int* lmax = new int[m];
			int* lmin = new int[m];

			// ************************************************************************
			// OPPM algorithm
			// ************************************************************************	
			START_WATCH(tKMP);
			for (int e = 0; e < EXPERIMENTS; e++) {
				cKMP = 0;
				for (int i = 0; i < cPat; i++) {
					location_tables(pat[i], lmax, lmin, m);
					failure_func(pat[i], phi, lmax, lmin, m);
					cKMP += kmp_search(pat[i], txt, phi, lmax, lmin, m, n);
				}
			}
			STOP_WATCH(tKMP);
			tKMP /= EXPERIMENTS;

			// ************************************************************************
			// Scaled OPPM algorithm
			// ************************************************************************
			START_WATCH_SCALING(tSKMP);
			for (int e = 0; e < EXPERIMENTS; e++) {
				cSKMP = 0;
				memset(caseNum, 0, sizeof(int) * NUM_RUN);
				memset(distri_runcase_k, 0, sizeof(int) * NUM_RUN * NUM_K);
				for (int i = 0; i < cPat; i++) {
					START_WATCH(prepTimeScaledPat);
					computeRunLengthString(pat[i], pat_ch, pat_run, m);
					if (pat_run.size() >= 4) {	// shift pat_ch to the left by one
						int a = pat_ch[0];
						for (unsigned int j = 0; j < pat_ch.size() - 1; j++)
							pat_ch[j] = pat_ch[j + 1];
						pat_ch[pat_ch.size() - 1] = a;
					}
					location_tables(pat_ch, lmax, lmin, (int)pat_ch.size());
					STOP_WATCH(prepTimeScaledPat);

					caseNum[pat_run.size()]++; // 런 개수 분포 계산
					if (pat_run.size() == 1) { // does not exist the quotient string
						START_WATCH(compTime);
						cSKMP += search1(txt_ch, txt_run, pat_ch, pat_run, txt_run.size(), pat_run.size());
						STOP_WATCH(compTime);
					}
					else if (pat_run.size() == 2) { // does not exist the quotient string
						START_WATCH(compTime);
						cSKMP += search2(txt, txt_ch, txt_run, pat_run, lmax, lmin, txt_run.size(), pat_run.size());
						STOP_WATCH(compTime);
					}
					else if (pat_run.size() == 3) { // does not exist the quotient string
						START_WATCH(compTime);
						cSKMP += search3(txt, txt_ch, txt_run, pat_run, lmax, lmin, txt_run.size(), pat_run.size());
						STOP_WATCH(compTime);
					}
					else {	// the length of the quotient string is longer than 1 
						START_WATCH(prepTimeScaledPat);
						vector<double> pat_quot;
						//// compute quotient string of pattern
						//pat_quot.resize(pat_run.size() - 3);		// m' - 3
						//for (unsigned k = 0; k < pat_run.size() - 3; k++) {
						//	pat_quot[k] = (double)pat_run[k + 1] / pat_run[k + 2];
						//}

						// we first run exact matching by the quotient string.
						// check lengthes of both end points (>= k)
						// and check order-isomorphism
						int* phi_quot = new int[pat_quot.size()];		// Assume that pat_quot.size() >= 2
						int* phi_ch = new int[pat_ch.size() - 2];
						failure_func(pat_quot, phi_quot, pat_quot.size());
						opfailure_func(&pat_ch[0], phi_ch, lmax, lmin, pat_ch.size() - 2);
						STOP_WATCH(prepTimeScaledPat);

						cSKMP += search4_kmp(txt, txt_ch, txt_run, txt_quot, pat_ch, pat_run, pat_quot, phi_quot, phi_ch, m, lmax, lmin, txt_run.size(), pat_run.size());

						pat_quot.clear();
						delete[] phi_quot;
						delete[] phi_ch;
					}
					pat_ch.clear();
					pat_run.clear();
				}
			}
			STOP_WATCH_SCALING(tSKMP);
			tSKMP /= EXPERIMENTS;

			printf("cnt : %d\n", ++cnt);
			printf("ALPHABET SIZE : %d\n", n);
			printf("TEXT LENGTH : %d\n", n);
			printf("T^R LENGTH : %d\n", txt_run.size());
			printf("PATTERN LENGTH : %d\n", m);

			PRINT_TIME("KMP_OPPM", prepTimeTxt + prepTimePat + tKMP, cKMP);
			PRINT_TIME("KMP_scaledOPPM", prepTimeTxt + prepTimeTxtSOPPM + prepTimePat + tSKMP, cSKMP);
			if (cKMP > cSKMP) {
				printf("< Error!!! >\n");
			}

			int sum = 0;
			printf("Number of runcase = {");
			for (int r = 0; r < NUM_RUN; r++) {
				printf("%d, ", caseNum[r]);
				sum += caseNum[r];
			}
			printf("sum = %d}\n", sum);

			sum = 0;
			printf("(Number of runs, k, occurrences)\n");
			for (int r = 1; r < NUM_RUN; r++) {
				for (int k = 1; k < NUM_K; k++) {
					if (distri_runcase_k[r][k] > 0) {
						// NUM_RUN, scale size k, occurrences
						printf("(%d, %d, %d)\n", r, k, distri_runcase_k[r][k]);
						sum += distri_runcase_k[r][k];
					}
				}
			}
			printf("sum of the occurrences = %d\n", sum);
			printf("\n\n");
			fflush(stdout);

			delete[] phi;
			delete[] lmax;
			delete[] lmin;
			for (int i = 0; i < cPat; i++) {
				delete[] pat[i];
			}
		}
		txt_quot.clear();
		txt_ch.clear();
		txt_run.clear();
		delete[] txt;
	}
	return 0;
}