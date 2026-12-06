/*  compress.c

This file is part of a program that implements a Software-Defined Radio.

Copyright (C) 2011, 2013, 2017 Warren Pratt, NR0V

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

This software is based upon the algorithm described by Peter Martinez, G3PLX,
in the January 2010 issue of RadCom magazine.

*/

#include "comm.h"

/** @brief Create a compressor
 * @param run The run status
 * @param buffsize The buffer size
 * @param inbuff The input buffer
 * @param outbuff The output buffer
 * @param gain The gain value
 * @return The created compressor
 * @details Creates a new compressor with the specified parameters.
 */
COMPRESSOR create_compressor (
				int run,
				int buffsize,
				double* inbuff,
				double* outbuff,
				double gain )
{
	COMPRESSOR a;
	a = (COMPRESSOR) malloc0 (sizeof (compressor));
	a->run = run;
	a->inbuff = inbuff;
	a->outbuff = outbuff;
	a->buffsize = buffsize;
	a->gain = gain;
	return a;
}

/** @brief Destroy a compressor
 * @param a The compressor to destroy
 * @details Destroys the specified compressor and frees its memory.
 */
void destroy_compressor (COMPRESSOR a)
{
	_aligned_free (a);
}

/** @brief Flush the compressor
 * @param a The compressor to flush
 * @details Flushes the specified compressor.
 */
void flush_compressor (COMPRESSOR a)
{

}

/** @brief Process the compressor
 * @param a The compressor to process
 * @details Processes the specified compressor.
 */
void xcompressor (COMPRESSOR a)
{
	int i;
	double mag;
	if (a->run)
		for (i = 0; i < a->buffsize; i++)
		{
			mag = sqrt(a->inbuff[2 * i + 0] * a->inbuff[2 * i + 0] + a->inbuff[2 * i + 1] * a->inbuff[2 * i + 1]);
			if (a->gain * mag > 1.0)
				a->outbuff[2 * i + 0] = a->inbuff[2 * i + 0] / mag;
			else
				a->outbuff[2 * i + 0] = a->inbuff[2 * i + 0] * a->gain;
			a->outbuff[2 * i + 1] = 0.0;
		}
	else if (a->inbuff != a->outbuff)
		memcpy(a->outbuff, a->inbuff, a->buffsize * sizeof (complex));
}

/** @brief Set the input and output buffers for the compressor
 * @param a The compressor
 * @param in The input buffer
 * @param out The output buffer
 * @details Sets the input and output buffers for the specified compressor.
 */
void setBuffers_compressor (COMPRESSOR a, double* in, double* out)
{
	a->inbuff = in;
	a->outbuff = out;
}

/** @brief Set the sample rate for the compressor
 * @param a The compressor
 * @param rate The sample rate
 * @details Sets the sample rate for the specified compressor.
 */
void setSamplerate_compressor (COMPRESSOR a, int rate)
{

}

/** @brief Set the buffer size for the compressor
 * @param a The compressor
 * @param size The buffer size
 * @details Sets the buffer size for the specified compressor.
 */
void setSize_compressor (COMPRESSOR a, int size)
{
	a->buffsize = size;
}

/********************************************************************************************************
*																										*
*											TXA Properties												*
*																										*
********************************************************************************************************/

/** @brief Set the run status for the TXA compressor
 * @param channel The channel number
 * @param run The run status
 * @details Sets the run status for the specified TXA compressor.
 */
PORT void
SetTXACompressorRun (int channel, int run)
{
	if (txa[channel].compressor.p->run != run)
	{
		EnterCriticalSection (&ch[channel].csDSP);
		txa[channel].compressor.p->run = run;
		TXASetupBPFilters (channel);
		LeaveCriticalSection (&ch[channel].csDSP);
	}
}

/** @brief Set the gain for the TXA compressor
 * @param channel The channel number
 * @param gain The gain value
 * @details Sets the gain for the specified TXA compressor.
 */
PORT void
SetTXACompressorGain (int channel, double gain)
{
	EnterCriticalSection (&ch[channel].csDSP);
	txa[channel].compressor.p->gain = pow (10.0, gain / 20.0);
	LeaveCriticalSection (&ch[channel].csDSP);
}
