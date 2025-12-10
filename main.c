#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdbool.h>
#include <ctype.h>

// -------------------------- CONSTANT DEFINITIONS --------------------------
#define E24_COUNT 24
// E24 standard component series (1% tolerance)
const double E24_SERIES[E24_COUNT] = {1.0,1.1,1.2,1.3,1.5,1.6,1.8,2.0,2.2,2.4,2.7,3.0,
                                      3.3,3.6,3.9,4.3,4.7,5.1,5.6,6.2,6.8,7.5,8.2,9.1};

#define E96_COUNT 96
// E96 standard component series (0.1% tolerance)
const double E96_SERIES[E96_COUNT] = {1.00,1.02,1.05,1.07,1.10,1.13,1.15,1.18,1.21,1.24,
                                      1.27,1.30,1.33,1.37,1.40,1.43,1.47,1.50,1.54,1.58,
                                      1.62,1.65,1.69,1.74,1.78,1.82,1.87,1.91,1.96,2.00,
                                      2.05,2.10,2.15,2.21,2.26,2.32,2.37,2.43,2.49,2.55,
                                      2.61,2.67,2.74,2.80,2.87,2.94,3.01,3.09,3.16,3.24,
                                      3.32,3.40,3.48,3.57,3.65,3.74,3.83,3.92,4.02,4.12,
                                      4.22,4.32,4.42,4.53,4.64,4.75,4.87,4.99,5.11,5.23,
                                      5.36,5.49,5.62,5.76,5.90,6.04,6.19,6.34,6.49,6.65,
                                      6.81,6.98,7.15,7.32,7.50,7.68,7.87,8.06,8.25,8.45,
                                      8.66,8.87,9.09,9.31,9.53,9.76};

#define MAX_COLOUR_LEN 20
const char *COLOUR_NAMES[] = {"black","brown","red","orange","yellow","green","blue","violet","grey","white","gold","silver"};
const double COLOUR_DIGITS[] = {0,1,2,3,4,5,6,7,8,9,-1,-2};       // Digit values for resistor color bands
const double COLOUR_MULTIPLIERS[] = {1e0,1e1,1e2,1e3,1e4,1e5,1e6,1e7,1e8,1e9,1e-1,1e-2}; // Multipliers for color bands
const double COLOUR_TOLERANCES[] = {0.01,0.01,0.02,0.0005,0.001,0.005,0.0025,0.001,0.0005,0.1,0.05,0.1}; // Tolerances (decimal)

// -------------------------- ENUMERATIONS --------------------------
// Scientific calculator operation types
typedef enum {ADD,SUBTRACT,MULTIPLY,DIVIDE,SINE,COSINE,TANGENT,LOG10,LN,SQUARE_ROOT,EXIT_CALC} CalcOperation;
// Filter type options
typedef enum {LOW_PASS_RC,HIGH_PASS_RC,BAND_PASS_RLC,BAND_STOP_RLC,EXIT_FILTER_TYPE} FilterType;

// -------------------------- STRUCT DEFINITIONS --------------------------
// Stores filter design parameters and calculated results
typedef struct {
    FilterType type;               // Filter type (LPF/HPF/BPF/BSF)
    double cutoff_freq_hz;         // Cutoff/center frequency (Hz)
    double source_impedance;       // Source impedance (ohms)
    int filter_order;              // Filter order (1st/2nd)
    double calculated_R;           // Calculated resistance (ohms)
    double calculated_C;           // Calculated capacitance (uF)
    double calculated_L;           // Calculated inductance (mH)
    double matched_R;              // Standard E24/E96 matched resistance
    double matched_C;              // Standard E24/E96 matched capacitance
    double matched_L;              // Standard E24/E96 matched inductance
    char series_choice[10];        // Selected standard series (E24/E96)
} FilterSpec;

// Stores resistor color code decoding results
typedef struct {
    int band_count;                // Number of color bands (4/5/6)
    char bands[MAX_COLOUR_LEN][MAX_COLOUR_LEN]; // Input color bands
    double resistance_ohms;        // Decoded resistance (ohms)
    double tolerance;              // Decoded tolerance (decimal)
    bool valid;                    // True if decoding is successful
} ResistorDecodeResult;

// -------------------------- UTILITY FUNCTION --------------------------
// Clear input buffer to avoid leftover characters
void clear_input_buffer(void) {
    while (getchar() != '\n');
}

// -------------------------- FILTER DESIGN FUNCTIONS --------------------------
// Validate filter input parameters (frequency/impedance/order)
bool validate_filter_inputs(double freq, double impedance, int order) {
    if (freq <= 0) {printf("Error: Frequency must be > 0 Hz.\n"); return false;}
    if (impedance <= 0) {printf("Error: Source impedance must be > 0 ohms.\n"); return false;}
    if (order != 1 && order != 2) {printf("Error: Only 1st/2nd order filters supported.\n"); return false;}
    return true;
}

// Match calculated value to nearest standard E24/E96 series value
double match_standard_component(double target, const double *series, int series_count) {
    if (target <= 0) return 0.0;
    double decade = 1.0, normalized_target = target;
    
    // Normalize target to 1.0-10.0 range for series matching
    while (normalized_target >= 10.0) {normalized_target /= 10.0; decade *= 10.0;}
    while (normalized_target < 1.0) {normalized_target *= 10.0; decade /= 10.0;}
    
    // Find closest value in standard series
    double closest_val = series[0];
    double min_diff = fabs(normalized_target - series[0]);
    for (int i = 1; i < series_count; i++) {
        double curr_diff = fabs(normalized_target - series[i]);
        if (curr_diff < min_diff) {min_diff = curr_diff; closest_val = series[i];}
    }
    return closest_val * decade;
}

// Calculate filter components (R/C/L) based on specifications
void calculate_filter_components(FilterSpec *spec) {
    const double PI = M_PI;
    double freq = spec->cutoff_freq_hz;
    double Zs = spec->source_impedance;
    double scale = (spec->filter_order == 2) ? 1.0/sqrt(2) : 1.0; // 2nd-order Butterworth scale

    switch (spec->type) {
        case LOW_PASS_RC:
            spec->calculated_R = Zs;
            spec->calculated_C = (1.0/(2*PI*freq*spec->calculated_R*scale))*1e6; // Convert to uF
            spec->calculated_L = 0.0;
            break;
        case HIGH_PASS_RC:
            spec->calculated_R = Zs;
            spec->calculated_C = (1.0/(2*PI*freq*spec->calculated_R*scale))*1e6;
            spec->calculated_L = 0.0;
            break;
        case BAND_PASS_RLC:
        case BAND_STOP_RLC:
            spec->calculated_R = Zs;
            spec->calculated_L = (Zs/(2*PI*freq))*1e3*scale; // Convert to mH
            spec->calculated_C = (1.0/(2*PI*freq*Zs))*1e6*scale; // Convert to uF
            break;
        default:
            printf("Error: Invalid filter type. Components not calculated.\n");
            return;
    }

    // Match components to selected standard series (E24/E96)
    if (strcmp(spec->series_choice, "E24") == 0) {
        spec->matched_R = match_standard_component(spec->calculated_R, E24_SERIES, E24_COUNT);
        spec->matched_C = match_standard_component(spec->calculated_C, E24_SERIES, E24_COUNT);
        if (spec->type == BAND_PASS_RLC || spec->type == BAND_STOP_RLC)
            spec->matched_L = match_standard_component(spec->calculated_L, E24_SERIES, E24_COUNT);
    } else if (strcmp(spec->series_choice, "E96") == 0) {
        spec->matched_R = match_standard_component(spec->calculated_R, E96_SERIES, E96_COUNT);
        spec->matched_C = match_standard_component(spec->calculated_C, E96_SERIES, E96_COUNT);
        if (spec->type == BAND_PASS_RLC || spec->type == BAND_STOP_RLC)
            spec->matched_L = match_standard_component(spec->calculated_L, E96_SERIES, E96_COUNT);
    }
}

// Save filter design to text file
void save_filter_design(const FilterSpec *spec) {
    char filename[50];
    printf("Enter filename to save (e.g., filter_design.txt): ");
    scanf("%s", filename);
    clear_input_buffer();

    FILE *file = fopen(filename, "w");
    if (!file) {printf("Error: Could not open file for writing.\n\n"); return;}
    fprintf(file, "FilterType:%d\nFrequencyHz:%.2f\nSourceImpedance:%.2f\nOrder:%d\nCalculatedR:%.2f\nCalculatedC:%.4f\nCalculatedL:%.4f\nMatchedR:%.2f\nMatchedC:%.4f\nMatchedL:%.4f\nSeries:%s\n",
            spec->type, spec->cutoff_freq_hz, spec->source_impedance, spec->filter_order,
            spec->calculated_R, spec->calculated_C, spec->calculated_L,
            spec->matched_R, spec->matched_C, spec->matched_L, spec->series_choice);
    fclose(file);
    printf("Design saved to %s successfully!\n\n", filename);
}

// Load filter design from text file
bool load_filter_design(FilterSpec *spec) {
    char filename[50];
    printf("Enter filename to load (e.g., filter_design.txt): ");
    scanf("%s", filename);
    clear_input_buffer();

    FILE *file = fopen(filename, "r");
    if (!file) {printf("Error: Could not open file for reading.\n"); return false;}

    char line[100];
    while (fgets(line, sizeof(line), file)) {
        double d_val; int i_val; char s_val[10];
        if (sscanf(line, "FilterType:%d", &i_val) == 1) spec->type = (FilterType)i_val;
        else if (sscanf(line, "FrequencyHz:%lf", &d_val) == 1) spec->cutoff_freq_hz = d_val;
        else if (sscanf(line, "SourceImpedance:%lf", &d_val) == 1) spec->source_impedance = d_val;
        else if (sscanf(line, "Order:%d", &i_val) == 1) spec->filter_order = i_val;
        else if (sscanf(line, "CalculatedR:%lf", &d_val) == 1) spec->calculated_R = d_val;
        else if (sscanf(line, "CalculatedC:%lf", &d_val) == 1) spec->calculated_C = d_val;
        else if (sscanf(line, "CalculatedL:%lf", &d_val) == 1) spec->calculated_L = d_val;
        else if (sscanf(line, "MatchedR:%lf", &d_val) == 1) spec->matched_R = d_val;
        else if (sscanf(line, "MatchedC:%lf", &d_val) == 1) spec->matched_C = d_val;
        else if (sscanf(line, "MatchedL:%lf", &d_val) == 1) spec->matched_L = d_val;
        else if (sscanf(line, "Series:%s", s_val) == 1) strcpy(spec->series_choice, s_val);
    }
    fclose(file);
    return true;
}

// Run automated benchmark tests for filter calculations
void run_filter_tests(void) {
    printf("--- Automated Filter Benchmark Tests ---\n");
    typedef struct {FilterType type; double freq; double impedance; int order; double exp_R; double exp_C; double exp_L;} FilterTestCase;
    FilterTestCase tests[] = {
        {LOW_PASS_RC, 1000.0, 50.0, 1, 50.0, 3.1831, 0.0},
        {HIGH_PASS_RC, 500.0, 75.0, 1, 75.0, 4.2441, 0.0},
        {BAND_PASS_RLC, 2000.0, 100.0, 2, 100.0, 0.7958, 7.9577}
    };
    int num_tests = sizeof(tests)/sizeof(FilterTestCase), passed = 0;

    for (int i = 0; i < num_tests; i++) {
        FilterSpec spec = {0};
        spec.type = tests[i].type;
        spec.cutoff_freq_hz = tests[i].freq;
        spec.source_impedance = tests[i].impedance;
        spec.filter_order = tests[i].order;
        strcpy(spec.series_choice, "E24");
        calculate_filter_components(&spec);

        bool r_ok = fabs((spec.calculated_R - tests[i].exp_R)/tests[i].exp_R) < 0.01;
        bool c_ok = fabs((spec.calculated_C - tests[i].exp_C)/tests[i].exp_C) < 0.01;
        bool l_ok = (spec.type != BAND_PASS_RLC && spec.type != BAND_STOP_RLC) ? true : 
                    fabs((spec.calculated_L - tests[i].exp_L)/tests[i].exp_L) < 0.01;

        if (r_ok && c_ok && l_ok) {printf("Test %d: PASSED\n", i+1); passed++;}
        else {
            printf("Test %d: FAILED\n", i+1);
            printf("  Expected R: %.2f | Calculated: %.2f\n  Expected C: %.4f | Calculated: %.4f\n",
                   tests[i].exp_R, spec.calculated_R, tests[i].exp_C, spec.calculated_C);
            if (spec.type == BAND_PASS_RLC || spec.type == BAND_STOP_RLC)
                printf("  Expected L: %.4f | Calculated: %.4f\n", tests[i].exp_L, spec.calculated_L);
        }
    }
    printf("\nTest Summary: %d/%d tests passed\n\n", passed, num_tests);
}

// Plot filter frequency response (ASCII graph, amplitude in dB)
void plot_filter_response(const FilterSpec *spec) {
    printf("--- ASCII Frequency Response Plot (Amplitude in dB) ---\n");
    const int NUM_POINTS = 40;
    double freq_min = spec->cutoff_freq_hz / 10.0, freq_max = spec->cutoff_freq_hz * 10.0;
    double freq_step = (freq_max - freq_min) / NUM_POINTS, f0 = spec->cutoff_freq_hz;
    double amplitudes[NUM_POINTS], frequencies[NUM_POINTS];

    // Calculate amplitude values for each frequency point
    for (int i = 0; i < NUM_POINTS; i++) {
        frequencies[i] = freq_min + i * freq_step;
        double f = frequencies[i];
        switch (spec->type) {
            case LOW_PASS_RC:
                amplitudes[i] = 20 * log10(1.0 / sqrt(1 + pow(f/f0, 2)));
                break;
            case HIGH_PASS_RC:
                amplitudes[i] = 20 * log10((f/f0) / sqrt(1 + pow(f/f0, 2)));
                break;
            case BAND_PASS_RLC:
                amplitudes[i] = 20 * log10(1.0 / sqrt(1 + pow((f/f0)-(f0/f), 2)));
                break;
            case BAND_STOP_RLC:
                amplitudes[i] = 20 * log10(fabs((f/f0)-(f0/f)) / sqrt(1 + pow((f/f0)-(f0/f), 2)));
                break;
            default:
                amplitudes[i] = 0.0;
        }
    }

    // Print Y-axis (dB) and data points
    for (int db = 20; db >= -40; db -= 5) {
        (db % 10 == 0) ? printf("%4d |", db) : printf("     |");
        for (int i = 0; i < NUM_POINTS; i++)
            printf((amplitudes[i] >= db-2.5 && amplitudes[i] < db+2.5) ? "*" : " ");
        printf("\n");
    }

    // Print X-axis (frequency)
    printf("     +");
    for (int i = 0; i < NUM_POINTS; i++) printf("-");
    printf("\n     |");
    for (int i = 0; i < NUM_POINTS; i++) {
        if (i == 0) {printf("%.0f", freq_min); i += snprintf(NULL, 0, "%.0f", freq_min) - 1;}
        else if (fabs(frequencies[i] - f0) < freq_step) {printf("%.0f", f0); i += snprintf(NULL, 0, "%.0f", f0) - 1;}
        else if (i == NUM_POINTS-1) {printf("%.0f", freq_max); i += snprintf(NULL, 0, "%.0f", freq_max) - 1;}
        else printf(" ");
    }
    printf("\n\n");
}

// Select filter type from user input
FilterType select_filter_type(void) {
    int choice;
    printf("--- Select Filter Type ---\n1. Low-Pass RC Filter\n2. High-Pass RC Filter\n3. Band-Pass RLC Filter\n4. Band-Stop RLC Filter\n5. Cancel\nEnter choice (1-5): ");
    while (scanf("%d", &choice) != 1 || choice < 1 || choice > 5) {
        clear_input_buffer();
        printf("Invalid input! Enter 1-5: ");
    }
    clear_input_buffer();
    printf("\n");

    switch (choice) {
        case 1: return LOW_PASS_RC;
        case 2: return HIGH_PASS_RC;
        case 3: return BAND_PASS_RLC;
        case 4: return BAND_STOP_RLC;
        default: return EXIT_FILTER_TYPE;
    }
}

// Display filter menu and handle user choices
void run_filter_design(void) {
    FilterSpec current_filter = {0};
    int choice;
    bool exit = false;

    while (!exit) {
        printf("--- Filter Design Helper Menu ---\n1. Design new filter\n2. Load saved design\n3. Save current design\n4. Run benchmark tests\n5. Plot response\n6. Return to main menu\nEnter choice (1-6): ");
        while (scanf("%d", &choice) != 1 || choice < 1 || choice > 6) {
            clear_input_buffer();
            printf("Invalid input! Enter 1-6: ");
        }
        clear_input_buffer();
        printf("\n");

        switch (choice) {
            case 1: // Design new filter
                current_filter.type = select_filter_type();
                if (current_filter.type == EXIT_FILTER_TYPE) break;

                printf("--- Filter Specification Input ---\n");
                printf("Enter cutoff/center frequency (Hz, >0): ");
                while (scanf("%lf", &current_filter.cutoff_freq_hz) != 1 || current_filter.cutoff_freq_hz <= 0) {
                    clear_input_buffer();
                    printf("Invalid frequency! Enter positive number: ");
                }

                printf("Enter source impedance (ohms, >0): ");
                while (scanf("%lf", &current_filter.source_impedance) != 1 || current_filter.source_impedance <= 0) {
                    clear_input_buffer();
                    printf("Invalid impedance! Enter positive number: ");
                }

                printf("Enter filter order (1/2): ");
                while (scanf("%d", &current_filter.filter_order) != 1 || (current_filter.filter_order != 1 && current_filter.filter_order != 2)) {
                    clear_input_buffer();
                    printf("Invalid order! Enter 1 or 2: ");
                }

                if (!validate_filter_inputs(current_filter.cutoff_freq_hz, current_filter.source_impedance, current_filter.filter_order)) {
                    printf("Input validation failed. Returning to menu.\n\n");
                    break;
                }

                printf("Select standard series (E24/E96): ");
                scanf("%s", current_filter.series_choice);
                clear_input_buffer();
                for (int i = 0; current_filter.series_choice[i]; i++) current_filter.series_choice[i] = toupper(current_filter.series_choice[i]);
                if (strcmp(current_filter.series_choice, "E24") != 0 && strcmp(current_filter.series_choice, "E96") != 0) {
                    printf("Invalid series! Defaulting to E24.\n");
                    strcpy(current_filter.series_choice, "E24");
                }

                calculate_filter_components(&current_filter);

                // Print results
                printf("\n--- Filter Design Results ---\nFilter Type: ");
                switch (current_filter.type) {
                    case LOW_PASS_RC: printf("Low-Pass RC\n"); break;
                    case HIGH_PASS_RC: printf("High-Pass RC\n"); break;
                    case BAND_PASS_RLC: printf("Band-Pass RLC\n"); break;
                    case BAND_STOP_RLC: printf("Band-Stop RLC\n"); break;
                }
                printf("Cutoff/Center Frequency: %.2f Hz\nSource Impedance: %.2f ohms\nOrder: %d\n",
                       current_filter.cutoff_freq_hz, current_filter.source_impedance, current_filter.filter_order);
                printf("Calculated R: %.2f ohms | Matched (%s): %.2f ohms\n",
                       current_filter.calculated_R, current_filter.series_choice, current_filter.matched_R);
                printf("Calculated C: %.4f uF | Matched (%s): %.4f uF\n",
                       current_filter.calculated_C, current_filter.series_choice, current_filter.matched_C);
                if (current_filter.type == BAND_PASS_RLC || current_filter.type == BAND_STOP_RLC)
                    printf("Calculated L: %.4f mH | Matched (%s): %.4f mH\n",
                           current_filter.calculated_L, current_filter.series_choice, current_filter.matched_L);
                printf("\n");
                break;

            case 2: // Load saved design
                if (load_filter_design(&current_filter)) {
                    printf("Design loaded successfully!\n--- Loaded Spec ---\nFilter Type: ");
                    switch (current_filter.type) {
                        case LOW_PASS_RC: printf("Low-Pass RC\n"); break;
                        case HIGH_PASS_RC: printf("High-Pass RC\n"); break;
                        case BAND_PASS_RLC: printf("Band-Pass RLC\n"); break;
                        case BAND_STOP_RLC: printf("Band-Stop RLC\n"); break;
                        default: printf("Unknown\n"); break;
                    }
                    printf("Frequency: %.2f Hz\nMatched R: %.2f ohms (%s)\nMatched C: %.4f uF (%s)\n",
                           current_filter.cutoff_freq_hz, current_filter.matched_R, current_filter.series_choice,
                           current_filter.matched_C, current_filter.series_choice);
                    if (current_filter.type == BAND_PASS_RLC || current_filter.type == BAND_STOP_RLC)
                        printf("Matched L: %.4f mH (%s)\n", current_filter.matched_L, current_filter.series_choice);
                    printf("\n");
                } else printf("Failed to load design.\n\n");
                break;

            case 3: // Save current design
                if (current_filter.calculated_R > 0) save_filter_design(&current_filter);
                else printf("No valid design to save. Create one first.\n\n");
                break;

            case 4: run_filter_tests(); break;
            case 5: // Plot response
                if (current_filter.calculated_R > 0) plot_filter_response(&current_filter);
                else printf("No valid design to plot. Create/load first.\n\n");
                break;
            case 6: exit = true; printf("Returning to main menu...\n\n"); break;
            default: printf("Invalid choice. Try again.\n\n"); break;
        }
    }
}

// -------------------------- RESISTOR COLOR CODE DECODER FUNCTIONS --------------------------
// Find index of color in COLOUR_NAMES array (-1 if not found)
int find_color_index(const char *color) {
    for (int i = 0; i < sizeof(COLOUR_NAMES)/sizeof(COLOUR_NAMES[0]); i++)
        if (strcmp(color, COLOUR_NAMES[i]) == 0) return i;
    return -1;
}

// Get valid color bands from user
void get_color_bands(int band_count, char bands[][MAX_COLOUR_LEN]) {
    printf("\nEnter color for each band (lowercase, e.g., 'red'):\n");
    printf("Supported colors: black, brown, red, orange, yellow, green, blue, violet, grey, white, gold, silver\n");
    for (int i = 0; i < band_count; i++) {
        bool valid = false;
        while (!valid) {
            printf("Band %d: ", i+1);
            scanf("%s", bands[i]);
            clear_input_buffer();
            for (int j = 0; bands[i][j]; j++) bands[i][j] = tolower(bands[i][j]); // Normalize to lowercase
            valid = (find_color_index(bands[i]) != -1);
            if (!valid) printf("Invalid color! Use supported colors.\n");
        }
    }
}

// Get number of color bands from user (4/5/6; 0 to cancel)
int get_band_count(void) {
    int count;
    printf("--- Resistor Color Code Decoder ---\n");
    printf("Enter number of color bands (4/5/6; 0 to cancel): ");
    while (scanf("%d", &count) != 1 || (count != 0 && count != 4 && count != 5 && count != 6)) {
        clear_input_buffer();
        printf("Invalid input! Enter 4/5/6 (0 to cancel): ");
    }
    clear_input_buffer();
    return (count == 0) ? -1 : count;
}

// Decode color bands to resistance and tolerance
ResistorDecodeResult decode_color_bands(int band_count, char bands[][MAX_COLOUR_LEN]) {
    ResistorDecodeResult res = {0};
    res.band_count = band_count;
    res.valid = true;
    for (int i = 0; i < band_count; i++) strcpy(res.bands[i], bands[i]);

    double d1, d2, d3 = 0.0, multiplier, tolerance;
    switch (band_count) {
        case 4:
            d1 = COLOUR_DIGITS[find_color_index(bands[0])];
            d2 = COLOUR_DIGITS[find_color_index(bands[1])];
            multiplier = COLOUR_MULTIPLIERS[find_color_index(bands[2])];
            tolerance = COLOUR_TOLERANCES[find_color_index(bands[3])];
            res.resistance_ohms = (d1*10 + d2) * multiplier;
            break;
        case 5:
            d1 = COLOUR_DIGITS[find_color_index(bands[0])];
            d2 = COLOUR_DIGITS[find_color_index(bands[1])];
            d3 = COLOUR_DIGITS[find_color_index(bands[2])];
            multiplier = COLOUR_MULTIPLIERS[find_color_index(bands[3])];
            tolerance = COLOUR_TOLERANCES[find_color_index(bands[4])];
            res.resistance_ohms = (d1*100 + d2*10 + d3) * multiplier;
            break;
        case 6:
            d1 = COLOUR_DIGITS[find_color_index(bands[0])];
            d2 = COLOUR_DIGITS[find_color_index(bands[1])];
            d3 = COLOUR_DIGITS[find_color_index(bands[2])];
            multiplier = COLOUR_MULTIPLIERS[find_color_index(bands[3])];
            tolerance = COLOUR_TOLERANCES[find_color_index(bands[4])];
            res.resistance_ohms = (d1*100 + d2*10 + d3) * multiplier;
            break;
        default:
            res.valid = false;
            printf("Error: Unsupported number of bands.\n");
    }
    res.tolerance = tolerance;
    return res;
}

// Display resistor decoding result
void display_decode_result(const ResistorDecodeResult *res) {
    printf("\n--- Resistor Decode Result ---\n");
    if (!res->valid) {printf("Decoding failed. Check inputs.\n\n"); return;}

    printf("Color Bands: ");
    for (int i = 0; i < res->band_count; i++) {
        printf("%s", res->bands[i]);
        if (i < res->band_count - 1) printf(" → ");
    }
    printf("\nResistance: ");
    if (res->resistance_ohms >= 1e6) printf("%.2f MΩ\n", res->resistance_ohms / 1e6);
    else if (res->resistance_ohms >= 1e3) printf("%.2f kΩ\n", res->resistance_ohms / 1e3);
    else printf("%.2f Ω\n", res->resistance_ohms);
    printf("Tolerance: ±%.2f%%\n\n", res->tolerance * 100);
}

// Run resistor color code decoder workflow
void run_resistor_decoder(void) {
    int band_count = get_band_count();
    if (band_count == -1) {printf("Returning to main menu...\n\n"); return;}

    char bands[MAX_COLOUR_LEN][MAX_COLOUR_LEN];
    get_color_bands(band_count, bands);
    ResistorDecodeResult res = decode_color_bands(band_count, bands);
    display_decode_result(&res);
}

// -------------------------- SCIENTIFIC CALCULATOR FUNCTIONS --------------------------
// Get valid numeric input from user
double get_calc_input(const char *prompt) {
    double value;
    while (1) {
        printf("%s", prompt);
        if (scanf("%lf", &value) == 1) {clear_input_buffer(); return value;}
        else {clear_input_buffer(); printf("Invalid input! Enter numeric value.\n");}
    }
}

// Calculate result based on selected operation
double calculate_result(CalcOperation op, double a, double b) {
    switch (op) {
        case ADD: return a + b;
        case SUBTRACT: return a - b;
        case MULTIPLY: return a * b;
        case DIVIDE: return a / b;
        case SINE: return sin(a);
        case COSINE: return cos(a);
        case TANGENT: return tan(a);
        case LOG10: return log10(a);
        case LN: return log(a);
        case SQUARE_ROOT: return sqrt(a);
        default: return 0.0;
    }
}

// Select calculator operation from user input
CalcOperation select_calc_operation(void) {
    int choice;
    printf("--- Select Operation ---\n1. Addition (+)\n2. Subtraction (-)\n3. Multiplication (*)\n4. Division (/)\n");
    printf("5. Sine (sin, radians)\n6. Cosine (cos, radians)\n7. Tangent (tan, radians)\n");
    printf("8. Logarithm (log10)\n9. Natural Logarithm (ln)\n10. Square Root (sqrt)\n11. Exit Calculator\n");
    printf("Enter choice (1-11): ");
    while (scanf("%d", &choice) != 1 || choice < 1 || choice > 11) {
        clear_input_buffer();
        printf("Invalid input! Enter 1-11: ");
    }
    clear_input_buffer();

    switch (choice) {
        case 1: return ADD; case 2: return SUBTRACT; case 3: return MULTIPLY; case 4: return DIVIDE;
        case 5: return SINE; case 6: return COSINE; case 7: return TANGENT;
        case 8: return LOG10; case 9: return LN; case 10: return SQUARE_ROOT;
        default: return EXIT_CALC;
    }
}

// Run scientific calculator workflow
void run_scientific_calc(void) {
    double input1, input2, result;
    CalcOperation op;
    bool exit = false;

    printf("--- Scientific Calculator ---\nSupports basic ops, trigonometry (radians), logs, and square root\n\n");
    while (!exit) {
        op = select_calc_operation();
        if (op == EXIT_CALC) {exit = true; printf("Returning to main menu...\n\n"); continue;}

        input1 = get_calc_input("Enter first number: ");
        input2 = (op >= ADD && op <= DIVIDE) ? get_calc_input("Enter second number: ") : 0.0;

        // Handle division by zero
        if (op == DIVIDE && input2 == 0.0) {printf("Error: Division by zero not allowed.\n\n"); continue;}

        result = calculate_result(op, input1, input2);
        printf("Result: %.4f\n\n", result);
    }
}

// -------------------------- MAIN FUNCTION --------------------------
int main(void) {
    int main_choice;
    bool exit_app = false;

    printf("=== Engineering Technical Toolkit ===\n");
    printf("A menu-driven tool for filter design, resistor decoding, and scientific calculations\n\n");

    while (!exit_app) {
        printf("--- Main Menu ---\n1. Filter Design Helper (RC/RLC, E24/E96)\n2. Resistor Color Code Decoder (4/5/6 bands)\n3. Scientific Calculator\n4. Exit\nEnter your choice (1-4): ");
        while (scanf("%d", &main_choice) != 1 || main_choice < 1 || main_choice > 4) {
            clear_input_buffer();
            printf("Invalid input! Enter 1-4: ");
        }
        clear_input_buffer();
        printf("\n");

        switch (main_choice) {
            case 1: run_filter_design(); break;
            case 2: run_resistor_decoder(); break;
            case 3: run_scientific_calc(); break;
            case 4: exit_app = true; printf("Exiting Engineering Technical Toolkit. Thank you!\n"); break;
            default: printf("Invalid choice. Try again.\n\n"); break;
        }
    }
    return 0;
}