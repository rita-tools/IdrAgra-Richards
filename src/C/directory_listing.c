#include <ctype.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <dirent.h>
#endif

static int has_txt_extension(const char *name)
{
    size_t n = strlen(name);
    return n >= 4 && name[n - 4] == '.' &&
           tolower((unsigned char)name[n - 3]) == 't' &&
           tolower((unsigned char)name[n - 2]) == 'x' &&
           tolower((unsigned char)name[n - 1]) == 't';
}

static int irrigation_method_id(const char *name)
{
    char *end;
    long id;

    if (!isdigit((unsigned char)name[0]) || !has_txt_extension(name)) return 0;
    id = strtol(name, &end, 10);
    if (id < 1 || id > 999) return 0;
    if (*end != '_' && strcmp(end, ".txt") != 0) return 0;
    return (int)id;
}

static int add_file(const char *name, int *ids, char *names,
                    int count, int max_files, int name_len)
{
    int id = irrigation_method_id(name);
    size_t length;

    if (id == 0) return count;
    if (count >= max_files) return -2;
    length = strlen(name);
    if (length >= (size_t)name_len) return -3;
    ids[count] = id;
    memcpy(names + (size_t)count * name_len, name, length + 1);
    return count + 1;
}

/* Returns the number of files found, or a negative value on error.
   names is a Fortran-friendly array of fixed-width, NUL-padded records. */
int list_idragra_irrigation_methods(const char *folder, int folder_len,
                                    int *ids, char *names,
                                    int max_files, int name_len)
{
    char path[4096];
    int count = 0;

    if (folder_len <= 0 || folder_len >= (int)sizeof(path)) return -1;
    memcpy(path, folder, (size_t)folder_len);
    path[folder_len] = '\0';
    memset(names, 0, (size_t)max_files * name_len);

#ifdef _WIN32
    {
        WIN32_FIND_DATAA entry;
        HANDLE search;
        size_t n = strlen(path);

        if (n + 3 >= sizeof(path)) return -1;
        if (n > 0 && path[n - 1] != '\\' && path[n - 1] != '/') path[n++] = '\\';
        path[n++] = '*';
        path[n] = '\0';

        search = FindFirstFileA(path, &entry);
        if (search == INVALID_HANDLE_VALUE) return -1;
        do {
            if (!(entry.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY)) {
                count = add_file(entry.cFileName, ids, names, count, max_files, name_len);
                if (count < 0) break;
            }
        } while (FindNextFileA(search, &entry));
        FindClose(search);
    }
#else
    {
        DIR *directory = opendir(path);
        struct dirent *entry;

        if (directory == NULL) return -1;
        while ((entry = readdir(directory)) != NULL) {
            count = add_file(entry->d_name, ids, names, count, max_files, name_len);
            if (count < 0) break;
        }
        closedir(directory);
    }
#endif
    return count;
}
