import os, sys, json, logging, pwd, stat

BASE_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LIB_DIR = os.path.join(BASE_DIR, 'lib')
CFG_DIR = os.path.join(BASE_DIR, 'cfg')
LOG_DIR = os.path.join(BASE_DIR, 'log')
OLD_VER_DIR = os.path.join(BASE_DIR, 'oldVersions')

def INFO(msg) :
    print('[INFO] '+msg)

def WARN(msg) :
    print('[WARNING] '+msg)

def parseJson(jsonFile) :
    """Parse a json file."""
    fh = open(jsonFile, 'r')
    jsonText = ''.join(fh.readlines())
    fh.close()
    return json.loads(jsonText)

def writeJson(obj, jsonFile) :
    """Write object into a json file."""
    jsonText = json.dumps(obj, sort_keys=True, indent=4)
    fh = open(jsonFile, 'w')
    fh.write(jsonText)
    fh.close()

def isPathReadable(path, user):
    user_info = pwd.getpwnam(user)
    uid = user_info.pw_uid
    gid = user_info.pw_gid
    s = os.stat(path)
    mode = s[stat.ST_MODE]
    return (
        ((s[stat.ST_UID] == uid) and (mode & stat.S_IRUSR > 0)) or
        ((s[stat.ST_GID] == gid) and (mode & stat.S_IRGRP > 0)) or
        (mode & stat.S_IROTH > 0)
     )

def isPathWritable(path, user):
    user_info = pwd.getpwnam(user)
    uid = user_info.pw_uid
    gid = user_info.pw_gid
    s = os.stat(path)
    mode = s[stat.ST_MODE]
    return (
        ((s[stat.ST_UID] == uid) and (mode & stat.S_IWUSR > 0)) or
        ((s[stat.ST_GID] == gid) and (mode & stat.S_IWGRP > 0)) or
        (mode & stat.S_IWOTH > 0)
     )

def isPathExecutable(path, user):
    user_info = pwd.getpwnam(user)
    uid = user_info.pw_uid
    gid = user_info.pw_gid
    s = os.stat(path)
    mode = s[stat.ST_MODE]
    return (
        ((s[stat.ST_UID] == uid) and (mode & stat.S_IXUSR > 0)) or
        ((s[stat.ST_GID] == gid) and (mode & stat.S_IXGRP > 0)) or
        (mode & stat.S_IXOTH > 0)
     )

