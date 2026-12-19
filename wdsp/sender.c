/*  sender.c

This file is part of a program that implements a Software-Defined Radio.

Copyright (C) 2013 Warren Pratt, NR0V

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

/**
 * @file sender.c
 * @brief Spectrum sender implementation for WDSP.
 * @details Copies complex input samples to a single-precision display buffer
 *          and forwards them to the spectrum interface.
 */

#include "comm.h"

/** @brief Allocate sender output storage. */
void calc_sender (SENDER a)
{
	a->out = (double *) malloc0 (a->size * sizeof (complex));
}

/** @brief Free sender output storage. */
void decalc_sender (SENDER a)
{
	_aligned_free (a->out);
}

/**
 * @brief Create a spectrum sender instance.
 * @param run Initial run state.
 * @param flag Spectrum-send enable flag.
 * @param mode Sender mode.
 * @param size Block size.
 * @param in Input complex-sample buffer.
 * @param arg0 Spectrum display argument.
 * @param arg1 Spectrum segment argument.
 * @param arg2 Spectrum offset argument.
 * @param arg3 Reserved sender argument.
 * @return Pointer to the allocated sender.
 */
SENDER create_sender (int run, int flag, int mode, int size, double* in, int arg0, int arg1, int arg2, int arg3)
{
	SENDER a = (SENDER) malloc0 (sizeof (sender));
	a->run = run;
	a->flag = flag;
	a->mode = mode;
	a->size = size;
	a->in = in;
	a->arg0 = arg0;
	a->arg1 = arg1;
	a->arg2 = arg2;
	a->arg3 = arg3;
	calc_sender (a);
	return a;
}

/** @brief Destroy a spectrum sender instance. */
void destroy_sender (SENDER a)
{
	decalc_sender (a);
	_aligned_free (a);
}

/** @brief Flush the spectrum sender output buffer. */
void flush_sender (SENDER a)
{
	memset (a->out, 0, a->size * sizeof (complex));
}

/** @brief Process and send one spectrum block. */
void xsender (SENDER a)
{
	if (a->run && a->flag)
	{
		switch (a->mode)
		{
		case 0:
			{
				int i;
				dINREAL* outf = (dINREAL *)a->out;
				for (i = 0; i < a->size; i++)
				{
					outf [2 * i + 0] = (dINREAL)a->in[2 * i + 0];
					outf [2 * i + 1] = (dINREAL)a->in[2 * i + 1];
				}
				Spectrum2 (1, a->arg0, a->arg1, a->arg2, outf);
				break;
			}
		}
	}
}

/** @brief Replace the spectrum sender input buffer. */
void setBuffers_sender (SENDER a, double* in)
{
	a->in = in;
}

/** @brief Handle a sender sample-rate update. */
void setSamplerate_sender (SENDER a, int rate)
{
	flush_sender (a);
}

/** @brief Change the spectrum sender block size. */
void setSize_sender (SENDER a, int size)
{
	decalc_sender (a);
	a->size = size;
	calc_sender (a);
}

/********************************************************************************************************
*																										*
*											RXA Properties												*
*																										*
********************************************************************************************************/

/**
 * @brief Configure RX spectrum-sender parameters.
 * @param channel RX channel index.
 * @param flag Spectrum-send enable flag.
 * @param disp Display identifier.
 * @param ss Spectrum segment size.
 * @param LO Spectrum offset.
 */
PORT
void SetRXASpectrum (int channel, int flag, int disp, int ss, int LO)
{
	SENDER a;
	EnterCriticalSection (&ch[channel].csDSP);
	a = rxa[channel].sender.p;
	a->flag = flag;
	a->arg0 = disp;
	a->arg1 = ss;
	a->arg2 = LO;
	LeaveCriticalSection (&ch[channel].csDSP);
}
