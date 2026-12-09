/*
 * gps_ca_code.c - GPS L1 C/A code, adapted from getCode() in gnss_codes.c.
 */
#include "gps_ca_code.h"

// G2 output taps (0-based register stages) per PRN, as in getCode()
static const int8_t gps_g2_taps[GPS_CA_MAX_PRN][2] = {
  {1, 5}, {2, 6}, {3, 7}, {4, 8}, {0, 8}, {1, 9}, {0, 7}, {1, 8}, {2, 9}, {1, 2},
  {2, 3}, {4, 5}, {5, 6}, {6, 7}, {7, 8}, {8, 9}, {0, 3}, {1, 4}, {2, 5}, {3, 6},
  {4, 7}, {5, 8}, {0, 2}, {3, 5}, {4, 6}, {5, 7}, {6, 8}, {7, 9}, {0, 5}, {1, 6},
  {2, 7}, {3, 8}, {4, 9}, {3, 9}, {0, 6}, {1, 7}, {3, 9}
};

// feedback taps (0-based): G1 = 1 + x^3 + x^10, G2 = 1 + x^2 + x^3 + x^6 + x^8 + x^9 + x^10
static const int8_t gps_g1_feedback[2] = { 2, 9 };
static const int8_t gps_g2_feedback[6] = { 1, 2, 5, 7, 8, 9 };

int gps_ca_code(uint32_t prn, uint32_t samples_per_chip, int8_t *out)
{
  int8_t g1[10], g2[10];
  uint32_t i, j, k = 0u;

  if (prn < 1u || prn > (uint32_t)GPS_CA_MAX_PRN || samples_per_chip < 1u)
  {
    return -1;
  }
  for (i = 0u; i < 10u; i++)
  {
    g1[i] = 1;
    g2[i] = 1;
  }

  for (i = 0u; i < (uint32_t)GPS_CA_CHIPS; i++)
  {
    int chip = (g1[9] + g2[gps_g2_taps[prn - 1u][0]] + g2[gps_g2_taps[prn - 1u][1]]) % 2;
    int f1 = 0, f2 = 0;

    for (j = 0u; j < samples_per_chip; j++)
    {
      out[k++] = (int8_t)(chip ? 1 : -1);
    }

    // shift G1 and G2
    for (j = 0u; j < 2u; j++)
    {
      f1 += g1[gps_g1_feedback[j]];
    }
    for (j = 0u; j < 6u; j++)
    {
      f2 += g2[gps_g2_feedback[j]];
    }
    for (j = 9u; j > 0u; j--)
    {
      g1[j] = g1[j - 1u];
      g2[j] = g2[j - 1u];
    }
    g1[0] = (int8_t)(f1 % 2);
    g2[0] = (int8_t)(f2 % 2);
  }
  return 0;
}
