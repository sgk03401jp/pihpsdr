/**
 * @brief 
 * @file delay.c
 */
/*  delay.c

This file is part of a program that implements a Software-Defined Radio.

Copyright (C) 2013, 2019 Warren Pratt, NR0V

This program is free software; you can redistribute it and/or
modify it under the terms of the GNU General Public License
as published by the Free Software Foundation; either version 2
of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, write to the Free Software
Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.

The author can be reached by email at

warren@wpratt.com

*/

#include "comm.h"

/** @brief Create a delay line
 * @param run The run status
 * @param size The buffer size
 * @param in The input buffer
 * @param out The output buffer
 * @param rate The sample rate
 * @param tdelta The time delta
 * @param tdelay The time delay
 * @return The created delay line
 * @details Creates a new delay line with the specified parameters.
 */
DELAY create_delay (int run, int size, double* in, double* out, int rate, double tdelta, double tdelay)
{
	DELAY a = (DELAY) malloc0 (sizeof (delay));
	a->run = run;
	a->size = size;
	a->in = in;
	a->out = out;
	a->rate = rate;
	a->tdelta = tdelta;
	a->tdelay = tdelay;
	a->L = (int)(0.5 + 1.0 / (a->tdelta * (double)a->rate));
	a->adelta = 1.0 / (a->rate * a->L);
	a->ft = 0.45 / (double)a->L;
	a->ncoef = (int)(60.0 / a->ft);
	a->ncoef = (a->ncoef / a->L + 1) * a->L;
	a->cpp = a->ncoef / a->L;
	a->phnum = (int)(0.5 + a->tdelay / a->adelta);
	a->snum = a->phnum / a->L;
	a->phnum %= a->L;
	a->idx_in = 0;
	a->adelay = a->adelta * (a->snum * a->L + a->phnum);
	a->h = fir_bandpass (a->ncoef,-a->ft, +a->ft, 1.0, 1, 0, (double)a->L);	
	a->rsize = a->cpp + (WSDEL - 1);
	a->ring = (double *) malloc0 (a->rsize * sizeof (complex));
	InitializeCriticalSectionAndSpinCount ( &a->cs_update, 2500 );
	return a;
}

/** @brief Destroy a delay line
 * @param a The delay line to destroy
 * @details Destroys the specified delay line and frees its memory.
 */
void destroy_delay (DELAY a)
{
	DeleteCriticalSection (&a->cs_update);
	_aligned_free (a->ring);
	_aligned_free (a->h);
	_aligned_free (a);
}

/** @brief Flush the delay line
 * @param a The delay line to flush
 * @details Flushes the specified delay line.
 */
void flush_delay (DELAY a)
{
	memset (a->ring, 0, a->cpp * sizeof (complex));
	a->idx_in = 0;
}

/** @brief Process the delay line
 * @param a The delay line to process
 * @details Processes the specified delay line.
 */
void xdelay (DELAY a)
{
	EnterCriticalSection (&a->cs_update);
	if (a->run)
	{
		int i, j, k, idx, n;
		double Itmp, Qtmp;
		for (i = 0; i < a->size; i++)
		{
			a->ring[2 * a->idx_in + 0] = a->in[2 * i + 0];
			a->ring[2 * a->idx_in + 1] = a->in[2 * i + 1];
			Itmp = 0.0;
			Qtmp = 0.0;
			if ((n = a->idx_in + a->snum) >= a->rsize) n -= a->rsize;
			for (j = 0, k = a->L - 1 - a->phnum; j < a->cpp; j++, k+= a->L)
			{
				if ((idx = n + j) >= a->rsize) idx -= a->rsize;
				Itmp += a->ring[2 * idx + 0] * a->h[k];
				Qtmp += a->ring[2 * idx + 1] * a->h[k];
			}
			a->out[2 * i + 0] = Itmp;
			a->out[2 * i + 1] = Qtmp;
			if (--a->idx_in < 0) a->idx_in = a->rsize - 1;
		}
	}
	else if (a->out != a->in)
		memcpy (a->out, a->in, a->size * sizeof (complex));
	LeaveCriticalSection (&a->cs_update);
}

/********************************************************************************************************
*																										*
*											  Properties												*
*																										*
********************************************************************************************************/

/** @brief Set the run status for the delay line
 * @param a The delay line
 * @param run The run status
 * @details Sets the run status for the specified delay line.
 */
void SetDelayRun (DELAY a, int run)
{
	EnterCriticalSection (&a->cs_update);
	a->run = run;
	LeaveCriticalSection (&a->cs_update);
}

/** @brief Set the delay value for the delay line
 * @param a The delay line
 * @param tdelay The time delay
 * @return The actual delay value
 * @details Sets the delay value for the specified delay line.
 */
double SetDelayValue (DELAY a, double tdelay)
{
	double adelay;
	EnterCriticalSection (&a->cs_update);
	a->tdelay = tdelay;
	a->phnum = (int)(0.5 + a->tdelay / a->adelta);
	a->snum = a->phnum / a->L;
	a->phnum %= a->L;
	a->adelay = a->adelta * (a->snum * a->L + a->phnum);
	adelay = a->adelay;
	LeaveCriticalSection (&a->cs_update);
	return adelay;
}

/** @brief Set the input and output buffers for the delay line
 * @param a The delay line
 * @param size The buffer size
 * @param in The input buffer
 * @param out The output buffer
 * @details Sets the input and output buffers for the specified delay line.
 */
void SetDelayBuffs (DELAY a, int size, double* in, double* out)
{
	EnterCriticalSection (&a->cs_update);
	a->size = size;
	a->in = in;
	a->out = out;
	LeaveCriticalSection (&a->cs_update);
}
